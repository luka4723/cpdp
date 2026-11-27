#include "ttcs.h"

#include "parallel.h"
#include "parameters.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <numeric>

namespace cpdp {
namespace {

// c_t(P): vertices closer than t to Q plus pairs closer than t to each other,
// and each position's share of them.
[[nodiscard]] int count_conflicts(const Problem& problem, const std::vector<int>& selected,
                                  double target, std::vector<int>& contribution,
                                  std::uint64_t& work) {
    contribution.assign(selected.size(), 0);
    int conflicts = 0;
    for (std::size_t i = 0; i < selected.size(); ++i) {
        if (problem.distance_to_q[static_cast<std::size_t>(selected[i])] + kEps < target) {
            ++conflicts;
            ++contribution[i];
        }
        for (std::size_t j = i + 1; j < selected.size(); ++j) {
            ++work;
            if (problem.distance(selected[i], selected[j]) + kEps < target) {
                ++conflicts;
                ++contribution[i];
                ++contribution[j];
            }
        }
    }
    return conflicts;
}

// The `limit` vertices of V_t \ P with the fewest conflicts with P; ties go to
// the larger separation, then to the smaller index.
[[nodiscard]] std::vector<int> build_shortlist(const Problem& problem,
                                               const std::vector<int>& vertices,
                                               const std::vector<int>& selected, double target,
                                               int limit, std::uint64_t& work) {
    struct Ranked {
        int vertex;
        int conflicts;
        double separation;
    };
    std::vector<char> is_selected(static_cast<std::size_t>(problem.n), 0);
    for (int v : selected) {
        is_selected[static_cast<std::size_t>(v)] = 1;
    }
    std::vector<Ranked> ranked;
    ranked.reserve(vertices.size());
    for (int v : vertices) {
        if (is_selected[static_cast<std::size_t>(v)] != 0) {
            continue;
        }
        int conflicts = 0;
        double separation = problem.distance_to_q[static_cast<std::size_t>(v)];
        for (int s : selected) {
            ++work;
            const double d = problem.distance(v, s);
            separation = std::min(separation, d);
            if (d + kEps < target) {
                ++conflicts;
            }
        }
        ranked.push_back({v, conflicts, separation});
    }
    std::sort(ranked.begin(), ranked.end(), [](const Ranked& a, const Ranked& b) {
        if (a.conflicts != b.conflicts) {
            return a.conflicts < b.conflicts;
        }
        if (!approximately_equal(a.separation, b.separation)) {
            return a.separation > b.separation;
        }
        return a.vertex < b.vertex;
    });
    if (ranked.size() > static_cast<std::size_t>(limit)) {
        ranked.resize(static_cast<std::size_t>(limit));
    }
    std::vector<int> shortlist;
    shortlist.reserve(ranked.size());
    for (const Ranked& r : ranked) {
        shortlist.push_back(r.vertex);
    }
    return shortlist;
}

// m_j for start j = i + 1 (1 <= i < K): from 0.2p (i = 1) to 0.8p (i = K - 1),
// evenly spaced, at least 4 and at most p.
[[nodiscard]] int perturbation_size(int p, int i, int start_count) {
    const int raw = start_count <= 2 ? p / 5
                                     : p * (start_count - 2 + 3 * (i - 1)) / (5 * (start_count - 2));
    return std::min(p, std::max(params::ttcs_min_perturbation, raw));
}

// P* followed by its perturbed copies: copy i replaces perturbation_size(p, i, K)
// random positions by random vertices of V_t. Duplicate starts are dropped.
[[nodiscard]] std::vector<std::vector<int>> perturbed_starts(const Problem& problem,
                                                             const std::vector<int>& vertices,
                                                             const Solution& incumbent,
                                                             std::mt19937_64& rng, int count) {
    std::vector<int> base = incumbent.selected;
    std::sort(base.begin(), base.end());
    std::vector<std::vector<int>> starts{base};
    if (count <= 1 || vertices.empty()) {
        return starts;
    }

    const int p = problem.p;
    std::vector<std::size_t> positions(base.size());
    std::iota(positions.begin(), positions.end(), std::size_t{0});
    std::uniform_int_distribution<std::size_t> pick_vertex(0, vertices.size() - 1);
    for (int i = 1; i < count; ++i) {
        const int size = perturbation_size(p, i, count);
        std::vector<int> selected = base;
        std::vector<char> in_selected(static_cast<std::size_t>(problem.n), 0);
        for (int v : selected) {
            in_selected[static_cast<std::size_t>(v)] = 1;
        }
        std::shuffle(positions.begin(), positions.end(), rng);
        for (int j = 0; j < size; ++j) {
            const std::size_t position = positions[static_cast<std::size_t>(j)];
            for (int attempt = 0; attempt < 32; ++attempt) {
                const int candidate = vertices[pick_vertex(rng)];
                if (in_selected[static_cast<std::size_t>(candidate)] == 0) {
                    in_selected[static_cast<std::size_t>(selected[position])] = 0;
                    selected[position] = candidate;
                    in_selected[static_cast<std::size_t>(candidate)] = 1;
                    break;
                }
            }
        }
        std::sort(selected.begin(), selected.end());
        if (std::find(starts.begin(), starts.end(), selected) == starts.end()) {
            starts.push_back(std::move(selected));
        }
    }
    return starts;
}

struct TabuSettings {
    int shortlist_size;
    int tenure;
    int rebuild_after;  // moves without a new minimum of c_t
    std::uint64_t budget;
};

struct StartResult {
    bool success = false;
    Solution solution;
    std::uint64_t work = 0;
};

// TabuSearch(P, t): minimises c_t over selections of size p. The leaving vertex
// is drawn among those with the most conflicts; the entering vertex is the
// shortlist vertex with the fewest resulting conflicts, then the largest
// separation, remaining ties at random. A vertex removed in move m may re-enter
// from move m + tenure on; earlier only if it removes all conflicts or nothing
// else can enter. After `rebuild_after` moves without a new minimum the
// shortlist is rebuilt; every second rebuild also swaps random vertices and
// clears the tabu list.
template <class Stop>
[[nodiscard]] StartResult tabu_search(const Problem& problem, const std::vector<int>& vertices,
                                      std::vector<int> selected, double target,
                                      const TabuSettings& settings, std::mt19937_64& rng,
                                      const Stop& stop) {
    std::uint64_t work = 0;
    std::vector<int> contribution;
    int conflicts = count_conflicts(problem, selected, target, contribution, work);
    int minimum_conflicts = conflicts;

    std::vector<int> tabu_until(static_cast<std::size_t>(problem.n), 0);
    std::vector<int> shortlist =
        build_shortlist(problem, vertices, selected, target, settings.shortlist_size, work);
    std::vector<char> is_selected(static_cast<std::size_t>(problem.n), 0);
    for (int v : selected) {
        is_selected[static_cast<std::size_t>(v)] = 1;
    }

    int moves = 0;
    int nonimproving_moves = 0;
    int shortlist_rebuilds = 0;
    bool conflicts_stale = false;  // after a random perturbation

    while (conflicts > 0 && !stop() && work < settings.budget) {
        conflicts = count_conflicts(problem, selected, target, contribution, work);
        conflicts_stale = false;
        minimum_conflicts = std::min(minimum_conflicts, conflicts);
        if (conflicts == 0) {
            break;
        }

        const int most = *std::max_element(contribution.begin(), contribution.end());
        std::vector<std::size_t> worst;
        for (std::size_t i = 0; i < contribution.size(); ++i) {
            if (contribution[i] == most) {
                worst.push_back(i);
            }
        }
        std::uniform_int_distribution<std::size_t> pick_worst(0, worst.size() - 1);
        const std::size_t leaving = worst[pick_worst(rng)];

        // Pass 0 skips tabu vertices that leave conflicts; pass 1 runs only if
        // pass 0 found nothing. Ties are resolved by reservoir sampling.
        int entering = -1;
        int entering_conflicts = std::numeric_limits<int>::max();
        double entering_separation = -kInf;
        int ties = 0;
        for (int pass = 0; pass < 2 && entering < 0; ++pass) {
            for (int candidate : shortlist) {
                if (is_selected[static_cast<std::size_t>(candidate)] != 0) {
                    continue;
                }
                int trial_conflicts = conflicts - contribution[leaving];
                double separation = problem.distance_to_q[static_cast<std::size_t>(candidate)];
                for (std::size_t i = 0; i < selected.size(); ++i) {
                    if (i == leaving) {
                        continue;
                    }
                    ++work;
                    const double d = problem.distance(candidate, selected[i]);
                    separation = std::min(separation, d);
                    if (d + kEps < target) {
                        ++trial_conflicts;
                    }
                }
                const bool tabu = tabu_until[static_cast<std::size_t>(candidate)] > moves;
                if (pass == 0 && tabu && trial_conflicts != 0) {
                    continue;
                }
                if (trial_conflicts < entering_conflicts ||
                    (trial_conflicts == entering_conflicts &&
                     separation > entering_separation + kEps)) {
                    entering = candidate;
                    entering_conflicts = trial_conflicts;
                    entering_separation = separation;
                    ties = 1;
                } else if (trial_conflicts == entering_conflicts &&
                           approximately_equal(separation, entering_separation)) {
                    ++ties;
                    if (std::uniform_int_distribution<int>(1, ties)(rng) == 1) {
                        entering = candidate;
                    }
                }
            }
        }
        if (entering < 0) {
            break;
        }

        const int removed = selected[leaving];
        selected[leaving] = entering;
        is_selected[static_cast<std::size_t>(removed)] = 0;
        is_selected[static_cast<std::size_t>(entering)] = 1;
        tabu_until[static_cast<std::size_t>(removed)] = moves + settings.tenure;
        conflicts = entering_conflicts;
        ++moves;
        if (conflicts < minimum_conflicts) {
            minimum_conflicts = conflicts;
            nonimproving_moves = 0;
        } else {
            ++nonimproving_moves;
        }

        if (nonimproving_moves >= settings.rebuild_after) {
            shortlist = build_shortlist(problem, vertices, selected, target, settings.shortlist_size,
                                        work);
            ++shortlist_rebuilds;
            nonimproving_moves = 0;
            if (shortlist_rebuilds % 2 == 0) {
                const int swaps = std::min(params::tabu_perturbation, problem.p);
                std::uniform_int_distribution<std::size_t> pick_position(0, selected.size() - 1);
                std::uniform_int_distribution<std::size_t> pick_vertex(0, vertices.size() - 1);
                for (int i = 0; i < swaps; ++i) {
                    const std::size_t position = pick_position(rng);
                    for (int attempt = 0; attempt < 16; ++attempt) {
                        const int candidate = vertices[pick_vertex(rng)];
                        if (is_selected[static_cast<std::size_t>(candidate)] == 0) {
                            is_selected[static_cast<std::size_t>(selected[position])] = 0;
                            selected[position] = candidate;
                            is_selected[static_cast<std::size_t>(candidate)] = 1;
                            break;
                        }
                    }
                }
                conflicts_stale = true;
                std::fill(tabu_until.begin(), tabu_until.end(), 0);
            }
        }
    }
    if (conflicts_stale) {
        conflicts = count_conflicts(problem, selected, target, contribution, work);
    }

    StartResult result;
    result.work = work;
    if (conflicts == 0) {
        std::sort(selected.begin(), selected.end());
        const bool distinct = std::adjacent_find(selected.begin(), selected.end()) == selected.end();
        if (distinct) {
            Solution candidate{selected, objective(problem, selected)};
            if (candidate.value + kEps >= target) {
                result.success = true;
                result.solution = std::move(candidate);
            }
        }
    }
    return result;
}

}  // namespace

TtcsResult target_threshold_clique_search(const Problem& problem, const std::vector<int>& active,
                                          const Solution& incumbent, std::mt19937_64& rng,
                                          const std::function<bool()>& should_stop,
                                          int start_count) {
    TtcsResult result;
    const double target = std::floor(incumbent.value + kEps) + 1.0;
    if (!std::isfinite(target) || should_stop()) {
        return result;
    }
    if (std::isfinite(problem.q_internal_min) && problem.q_internal_min + kEps < target) {
        return result;
    }
    const std::vector<int> vertices = q_compatible(problem, target, active);  // V_t
    if (vertices.size() < static_cast<std::size_t>(problem.p)) {
        return result;
    }

    const int p = problem.p;
    const TabuSettings settings{
        std::min(static_cast<int>(vertices.size()),
                 std::max(params::tabu_shortlist_floor, params::tabu_shortlist_per_p * p)),
        std::max(params::tabu_tenure_floor,
                 static_cast<int>(std::ceil(std::sqrt(static_cast<double>(std::max(1, p)))))),
        std::max(params::tabu_rebuild_floor, params::tabu_rebuild_per_p * p),
        params::ttcs_start_budget};

    const std::vector<std::vector<int>> starts =
        perturbed_starts(problem, vertices, incumbent, rng, start_count);

    // Seeds are drawn from the main stream, so it advances the same way for any
    // number of threads. Starts after a known success are abandoned; work is
    // counted up to the winner (all starts on failure), also independently of
    // the number of threads.
    const std::size_t count = starts.size();
    std::vector<std::uint64_t> seeds(count);
    for (std::uint64_t& seed : seeds) {
        seed = rng();
    }
    std::vector<StartResult> outcomes(count);
    std::atomic<std::size_t> best_success{count};  // smallest successful start index
    std::atomic<std::size_t> next_start{0};

    const auto run_start = [&](std::size_t start_index) {
        std::mt19937_64 start_rng(seeds[start_index]);
        const auto stop = [&] {
            return should_stop() || best_success.load(std::memory_order_relaxed) < start_index;
        };
        outcomes[start_index] =
            tabu_search(problem, vertices, starts[start_index], target, settings, start_rng, stop);
        if (outcomes[start_index].success) {
            std::size_t known = best_success.load();
            while (start_index < known && !best_success.compare_exchange_weak(known, start_index)) {
            }
        }
    };
    for_each_range(count, count > 1,
                   [&](std::size_t, std::size_t, std::size_t) {
                       for (std::size_t i = next_start.fetch_add(1); i < count;
                            i = next_start.fetch_add(1)) {
                           if (best_success.load() > i) {
                               run_start(i);
                           }
                       }
                   });

    for (std::size_t i = 0; i < count; ++i) {
        result.work += outcomes[i].work;
        if (outcomes[i].success) {
            result.success = true;
            result.solution = std::move(outcomes[i].solution);
            break;
        }
    }
    return result;
}

}  // namespace cpdp
