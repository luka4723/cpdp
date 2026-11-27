#include "vns.h"

#include "local_search.h"
#include "parallel.h"
#include "parameters.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <limits>
#include <optional>
#include <utility>

namespace cpdp {
namespace {

thread_local VertexMarker in_selection;

// A \ P, in the order of `active`.
[[nodiscard]] std::vector<int> outside_vertices(const Problem& problem,
                                                const std::vector<int>& active,
                                                const std::vector<int>& selected) {
    in_selection.reset(static_cast<std::size_t>(problem.n));
    for (int v : selected) {
        in_selection.insert(v);
    }
    std::vector<int> outside;
    outside.reserve(active.size());
    for (int v : active) {
        if (!in_selection.contains(v)) {
            outside.push_back(v);
        }
    }
    return outside;
}

// The three smallest distances from an outside vertex to the selected
// vertices, with positions: enough to know its nearest remaining selected
// vertex after any two positions leave.
struct NearestThree {
    std::array<Distance, 3> distance{std::numeric_limits<Distance>::max(),
                                     std::numeric_limits<Distance>::max(),
                                     std::numeric_limits<Distance>::max()};
    std::array<std::uint32_t, 3> position{std::numeric_limits<std::uint32_t>::max(),
                                          std::numeric_limits<std::uint32_t>::max(),
                                          std::numeric_limits<std::uint32_t>::max()};

    void insert(Distance d, std::size_t pos) {
        for (std::size_t slot = 0; slot < 3; ++slot) {
            if (d < distance[slot]) {
                for (std::size_t move = 2; move > slot; --move) {
                    distance[move] = distance[move - 1];
                    position[move] = position[move - 1];
                }
                distance[slot] = d;
                position[slot] = static_cast<std::uint32_t>(pos);
                return;
            }
        }
    }

    [[nodiscard]] double nearest_without(std::size_t first, std::size_t second) const {
        for (std::size_t slot = 0; slot < 3; ++slot) {
            if (position[slot] != first && position[slot] != second) {
                return distance[slot];
            }
        }
        return kInf;
    }
};

// One term of f: d(selected[first], Q) if second is unset, otherwise
// d(selected[first], selected[second]).
struct ObjectiveTerm {
    double value = kInf;
    std::uint32_t first = std::numeric_limits<std::uint32_t>::max();
    std::uint32_t second = std::numeric_limits<std::uint32_t>::max();
};

// All terms of f in increasing order; f without two positions is the first
// term that avoids both.
[[nodiscard]] std::vector<ObjectiveTerm> sorted_objective_terms(const Problem& problem,
                                                                const std::vector<int>& selected) {
    std::vector<ObjectiveTerm> terms;
    for (std::size_t i = 0; i < selected.size(); ++i) {
        terms.push_back({problem.distance_to_q[static_cast<std::size_t>(selected[i])],
                         static_cast<std::uint32_t>(i), std::numeric_limits<std::uint32_t>::max()});
    }
    for (std::size_t i = 0; i < selected.size(); ++i) {
        for (std::size_t j = i + 1; j < selected.size(); ++j) {
            terms.push_back({problem.distance(selected[i], selected[j]),
                             static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(j)});
        }
    }
    std::stable_sort(terms.begin(), terms.end(),
                     [](const ObjectiveTerm& a, const ObjectiveTerm& b) { return a.value < b.value; });
    return terms;
}

[[nodiscard]] double objective_without_two(const Problem& problem,
                                           const std::vector<ObjectiveTerm>& terms,
                                           std::size_t first, std::size_t second) {
    if (!terms.empty() && problem.q_internal_min <= terms.front().value) {
        return problem.q_internal_min;
    }
    for (const ObjectiveTerm& term : terms) {
        if (term.first != first && term.first != second && term.second != first &&
            term.second != second) {
            return std::min(problem.q_internal_min, term.value);
        }
    }
    return problem.q_internal_min;
}

// Per-round data for evaluate_pair_swap(). For an outside vertex o whose
// nearest selected position does not leave, its value is
// key[o] = min(d(o, Q), distance to the nearest selected vertex).
struct PairScanData {
    std::vector<double> key;
    std::vector<std::uint32_t> order;                    // by key desc, index asc
    std::vector<std::vector<std::uint32_t>> by_nearest;  // per nearest position
};

// Removes positions (first, second) and inserts two outside vertices greedily,
// one by one (larger value first, ties to the smaller vertex index). Vertices
// whose nearest selected position leaves are evaluated directly; the others in
// decreasing order of key, which bounds their value, until the bound drops
// below the best value found.
[[nodiscard]] std::optional<Solution> evaluate_pair_swap(
    const Problem& problem, const Solution& current, const std::vector<int>& outside,
    const std::vector<NearestThree>& nearest, const std::vector<ObjectiveTerm>& terms,
    const PairScanData& scan, std::size_t first, std::size_t second) {
    const double base = objective_without_two(problem, terms, first, second);
    const auto value_of = [&](std::uint32_t o) {
        return std::min(problem.distance_to_q[static_cast<std::size_t>(outside[o])],
                        nearest[o].nearest_without(first, second));
    };
    const auto removed = [&](std::uint32_t o) {
        const std::uint32_t pos = nearest[o].position[0];
        return pos == first || pos == second;
    };
    // Best (value desc, vertex asc) over all o != skip of min(cap, value(o), extra(o)).
    const auto best_over = [&](double cap, int skip, auto extra) {
        int best_vertex = -1;
        double best_value = -kInf;
        const auto consider = [&](std::uint32_t o) {
            const int v = outside[o];
            if (v == skip) {
                return;
            }
            const double value = std::min({cap, value_of(o), extra(v)});
            if (best_vertex < 0 || value > best_value ||
                (value == best_value && v < best_vertex)) {
                best_value = value;
                best_vertex = v;
            }
        };
        for (std::size_t pos : {first, second}) {
            for (std::uint32_t o : scan.by_nearest[pos]) {
                consider(o);
            }
        }
        for (std::uint32_t o : scan.order) {
            if (best_vertex >= 0 && std::min(cap, scan.key[o]) < best_value) {
                break;
            }
            if (!removed(o)) {
                consider(o);
            }
        }
        return std::pair{best_vertex, best_value};
    };

    const auto [entering1, value1] = best_over(base, -1, [](int) { return kInf; });
    if (entering1 < 0) {
        return std::nullopt;
    }
    const auto [entering2, value2] =
        best_over(value1, entering1, [&](int v) { return problem.distance(v, entering1); });
    if (entering2 < 0) {
        return std::nullopt;
    }
    std::vector<int> selected;
    selected.reserve(current.selected.size());
    for (std::size_t i = 0; i < current.selected.size(); ++i) {
        if (i != first && i != second) {
            selected.push_back(current.selected[i]);
        }
    }
    selected.push_back(entering1);
    selected.push_back(entering2);
    std::sort(selected.begin(), selected.end());
    return Solution{std::move(selected), value2};
}

// Constrained N3 descent: at most p rounds; each round evaluates up to 64
// random leaving pairs with at least one bottleneck vertex and moves to the
// best result if it improves.
[[nodiscard]] Solution n3_descent(const Problem& problem, const std::vector<int>& active,
                                  Solution current, std::mt19937_64& rng) {
    if (problem.p < 2 || static_cast<int>(active.size()) - problem.p < 2 ||
        reaches_q_cap(problem, current)) {
        return current;
    }
    const bool parallel = team_size() > 1;

    for (int round = 0; round < std::max(1, problem.p); ++round) {
        const std::vector<std::size_t> bottlenecks = bottleneck_positions(problem, current);
        if (bottlenecks.empty()) {
            break;
        }
        const std::vector<ObjectiveTerm> terms = sorted_objective_terms(problem, current.selected);

        std::vector<std::pair<std::size_t, std::size_t>> pairs;
        for (std::size_t first : bottlenecks) {
            for (std::size_t second = 0; second < current.selected.size(); ++second) {
                if (first == second) {
                    continue;
                }
                const std::pair<std::size_t, std::size_t> pair{std::min(first, second),
                                                               std::max(first, second)};
                if (std::find(pairs.begin(), pairs.end(), pair) == pairs.end()) {
                    pairs.push_back(pair);
                }
            }
        }
        std::shuffle(pairs.begin(), pairs.end(), rng);
        if (pairs.size() > static_cast<std::size_t>(params::n3_pair_samples)) {
            pairs.resize(static_cast<std::size_t>(params::n3_pair_samples));
        }

        const std::vector<int> outside = outside_vertices(problem, active, current.selected);
        std::vector<NearestThree> nearest(outside.size());
        NearestThree* const nearest_data = nearest.data();
        const int* const outside_data = outside.data();
        for_each_range(outside.size(), parallel && outside.size() >= 4096,
                       [&](std::size_t begin, std::size_t end, std::size_t) {
                           for (std::size_t i = 0; i < current.selected.size(); ++i) {
                               const Distance* const row = problem.row(current.selected[i]);
                               for (std::size_t o = begin; o < end; ++o) {
                                   nearest_data[o].insert(row[outside_data[o]], i);
                               }
                           }
                       });

        PairScanData scan;
        scan.key.resize(outside.size());
        scan.order.resize(outside.size());
        scan.by_nearest.assign(current.selected.size(), {});
        for (std::size_t o = 0; o < outside.size(); ++o) {
            scan.key[o] = std::min(problem.distance_to_q[static_cast<std::size_t>(outside[o])],
                                   static_cast<double>(nearest[o].distance[0]));
            scan.order[o] = static_cast<std::uint32_t>(o);
            scan.by_nearest[nearest[o].position[0]].push_back(static_cast<std::uint32_t>(o));
        }
        std::stable_sort(scan.order.begin(), scan.order.end(),
                         [&](std::uint32_t x, std::uint32_t y) { return scan.key[x] > scan.key[y]; });

        // Pairs are evaluated independently and compared in sampled order.
        std::vector<std::optional<Solution>> results(pairs.size());
        const auto evaluate = [&](std::size_t index) {
            results[index] = evaluate_pair_swap(problem, current, outside, nearest, terms, scan,
                                                pairs[index].first, pairs[index].second);
        };
        const bool parallel_pairs =
            parallel && pairs.size() >= 2 && outside.size() * pairs.size() >= 32768;
        // team_size() is only meaningful here, on the calling thread.
        const bool dynamic_claiming = parallel_pairs && team_size() > 4;
        std::atomic<std::size_t> next_pair{0};
        for_each_range(pairs.size(), parallel_pairs,
                       [&](std::size_t begin, std::size_t end, std::size_t) {
                           if (!dynamic_claiming) {
                               for (std::size_t i = begin; i < end; ++i) {
                                   evaluate(i);
                               }
                               return;
                           }
                           for (std::size_t i = next_pair.fetch_add(1); i < pairs.size();
                                i = next_pair.fetch_add(1)) {
                               evaluate(i);
                           }
                       });

        Solution best_round = current;
        for (std::optional<Solution>& result : results) {
            if (result && improves(problem, *result, best_round)) {
                best_round = std::move(*result);
            }
        }
        if (!improves(problem, best_round, current)) {
            break;
        }
        current = std::move(best_round);
        if (reaches_q_cap(problem, current)) {
            break;
        }
    }
    return current;
}

[[nodiscard]] std::uint64_t splitmix64(std::uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

// Order-independent hash of a selection; no random numbers are drawn.
[[nodiscard]] std::uint64_t selection_hash(const std::vector<int>& selection) {
    std::uint64_t h = 0;
    for (int v : selection) {
        h ^= splitmix64(static_cast<std::uint64_t>(v));
    }
    return h;
}

}  // namespace

bool KnownOptima::contains(const std::vector<int>& sorted_selection) const {
    const auto [first, last] = map_.equal_range(selection_hash(sorted_selection));
    for (auto it = first; it != last; ++it) {
        if (it->second == sorted_selection) {
            return true;
        }
    }
    return false;
}

void KnownOptima::insert(const std::vector<int>& sorted_selection) {
    if (map_.size() >= kCapacity || contains(sorted_selection)) {
        return;
    }
    map_.emplace(selection_hash(sorted_selection), sorted_selection);
}

Solution variable_neighborhood_descent(const Problem& problem, const std::vector<int>& active,
                                       Solution current, bool start_n1_optimal,
                                       KnownOptima& known, std::mt19937_64& rng) {
    bool n1_optimal = start_n1_optimal;
    bool n2_optimal = false;
    bool known_optimum = known.contains(current.selected);

    int neighborhood = 1;
    while (neighborhood <= 3 && !reaches_q_cap(problem, current)) {
        if (neighborhood <= 2) {
            if (known_optimum || (neighborhood == 1 ? n1_optimal : n2_optimal)) {
                ++neighborhood;
                continue;
            }
            // N2 is reached only on an N1-optimal selection.
            Solution candidate =
                neighborhood == 1
                    ? swap_descent(problem, active, current.selected, SwapScope::Bottleneck)
                    : swap_descent(problem, active, current.selected, SwapScope::All,
                                   /*skip_n1_checked=*/true);
            if (improves(problem, candidate, current)) {
                current = std::move(candidate);
                n1_optimal = true;  // N1 is a subset of N2
                n2_optimal = neighborhood == 2;
                known_optimum = known.contains(current.selected);
                neighborhood = 1;
            } else {
                (neighborhood == 1 ? n1_optimal : n2_optimal) = true;
                ++neighborhood;
            }
            continue;
        }
        Solution candidate = n3_descent(problem, active, current, rng);
        if (improves(problem, candidate, current)) {
            current = std::move(candidate);
            n1_optimal = false;
            n2_optimal = false;
            known_optimum = known.contains(current.selected);
            neighborhood = 1;
        } else {
            ++neighborhood;
        }
    }
    if (neighborhood > 3 && ((n1_optimal && n2_optimal) || known_optimum)) {
        known.insert(current.selected);
    }
    return current;
}

Solution shake(const Problem& problem, const std::vector<int>& active, const Solution& incumbent,
               int k, std::mt19937_64& rng) {
    if (reaches_q_cap(problem, incumbent)) {
        return incumbent;
    }
    std::vector<int> outside = outside_vertices(problem, active, incumbent.selected);
    const int swaps = std::min({k, problem.p, static_cast<int>(outside.size())});
    if (swaps <= 0) {
        return incumbent;
    }

    std::vector<std::size_t> leaving;
    const std::vector<std::size_t> bottlenecks = bottleneck_positions(problem, incumbent);
    if (!bottlenecks.empty()) {
        std::uniform_int_distribution<std::size_t> pick(0, bottlenecks.size() - 1);
        leaving.push_back(bottlenecks[pick(rng)]);
    }
    std::vector<std::size_t> others;
    for (std::size_t i = 0; i < incumbent.selected.size(); ++i) {
        if (leaving.empty() || i != leaving.front()) {
            others.push_back(i);
        }
    }
    std::shuffle(others.begin(), others.end(), rng);
    while (static_cast<int>(leaving.size()) < swaps) {
        leaving.push_back(others.back());
        others.pop_back();
    }
    std::shuffle(outside.begin(), outside.end(), rng);

    std::vector<int> shaken = incumbent.selected;
    for (int i = 0; i < swaps; ++i) {
        shaken[leaving[static_cast<std::size_t>(i)]] = outside[static_cast<std::size_t>(i)];
    }
    std::sort(shaken.begin(), shaken.end());
    return {shaken, objective(problem, shaken)};
}

}  // namespace cpdp
