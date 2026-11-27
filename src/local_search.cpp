#include "local_search.h"

#include "parallel.h"

#include <algorithm>
#include <cstdint>
#include <iterator>
#include <limits>
#include <stdexcept>

namespace cpdp {
namespace {

constexpr Distance kMaxDistance = std::numeric_limits<Distance>::max();

// Minimum sizes for running a kernel on the thread team.
constexpr std::size_t kParallelActive = 4096;  // active vertices
constexpr std::size_t kParallelPairs = 8192;   // (leaving position, entering vertex) pairs

// An outside active vertex that may enter.
struct OutsideCandidate {
    int vertex = -1;
    std::uint32_t active_index = 0;
    Distance nearest = kMaxDistance;  // two smallest distances to the selected vertices
    Distance second_nearest = kMaxDistance;
    std::uint32_t nearest_position = 0;
    // Selected vertices closer than f(P): with one such conflict, only removing
    // that position can admit the vertex (with two or more it is dropped).
    std::uint16_t conflicts = 0;
    std::uint32_t conflict_position = std::numeric_limits<std::uint32_t>::max();
};

// The two smallest (distance, position) pairs of an active vertex, in lexicographic order.
struct NearestTwo {
    Distance d0 = kMaxDistance;
    Distance d1 = kMaxDistance;
    std::uint32_t pos0 = 0;
    std::uint32_t pos1 = 0;

    void insert(Distance d, std::uint32_t pos) {
        if (d < d0 || (d == d0 && pos < pos0)) {
            d1 = d0;
            pos1 = pos0;
            d0 = d;
            pos0 = pos;
        } else if (d < d1 || (d == d1 && pos < pos1)) {
            d1 = d;
            pos1 = pos;
        }
    }

    void rebuild(const Distance* distances, std::size_t p) {
        *this = NearestTwo{};
        for (std::size_t i = 0; i < p; ++i) {
            insert(distances[i], static_cast<std::uint32_t>(i));
        }
    }
};

struct Scratch {
    std::vector<Distance> cache;  // cache[a * p + i] = D(active[a], selected[i])
    std::vector<NearestTwo> nearest;
    std::vector<OutsideCandidate> slots;
    std::vector<unsigned char> keep;
    std::vector<OutsideCandidate> outside;
    std::vector<std::size_t> removable;
    std::vector<double> value_without;
    std::vector<DistanceProfile> profile_without;
    std::vector<Distance> entering_profiles;  // memo, row width |Q| + p
    std::vector<unsigned char> entering_ready;
    VertexMarker in_selection;
};

thread_local Scratch scratch;

// Swapping selected[i] for v removes the distances incident to selected[i]
// from the profile and adds those incident to v. Both parts are kept sorted,
// so the profile of a swap is a merge instead of a sort.

// profile(selected) without the distances incident to selected[position].
void profile_without_position(const Problem& problem, const std::vector<int>& selected,
                              std::size_t position, const DistanceProfile& profile,
                              DistanceProfile& edges, DistanceProfile& incident,
                              DistanceProfile& output) {
    const int leaving = selected[position];
    edges.clear();
    for (std::size_t i = 0; i < selected.size(); ++i) {
        if (i != position) {
            edges.push_back(problem.raw_distance(leaving, selected[i]));
        }
    }
    std::sort(edges.begin(), edges.end());
    const Distance* q_row = problem.sorted_q_row(leaving);
    incident.clear();
    std::merge(q_row, q_row + problem.q_count, edges.begin(), edges.end(),
               std::back_inserter(incident));

    output.clear();
    std::size_t next = 0;
    for (Distance value : profile) {
        if (next < incident.size() && value == incident[next]) {
            ++next;
        } else {
            output.push_back(value);
        }
    }
    if (next != incident.size()) {
        throw std::logic_error("Profile subtraction: incident edge not found.");
    }
}

// Compares merge(base, entering minus one copy of `excluded`) with `other`
// without building the merge. `excluded` is the distance from the entering
// vertex to the leaving one.
[[nodiscard]] int compare_merged(const DistanceProfile& base, const Distance* entering,
                                 std::size_t entering_size, Distance excluded,
                                 const DistanceProfile& other) {
    std::size_t b = 0;
    std::size_t e = 0;
    std::size_t o = 0;
    bool skipped = false;
    while (b < base.size() || e < entering_size) {
        if (!skipped && e < entering_size && entering[e] == excluded) {
            skipped = true;
            ++e;
            continue;
        }
        const Distance value =
            (e >= entering_size || (b < base.size() && base[b] <= entering[e])) ? base[b++]
                                                                                 : entering[e++];
        if (value != other[o]) {
            return value > other[o] ? 1 : -1;
        }
        ++o;
    }
    if (!skipped) {
        throw std::logic_error("Profile merge: excluded edge not found.");
    }
    return 0;
}

void merge_into(const DistanceProfile& base, const Distance* entering, std::size_t entering_size,
                Distance excluded, DistanceProfile& output) {
    output.clear();
    std::size_t b = 0;
    std::size_t e = 0;
    bool skipped = false;
    while (b < base.size() || e < entering_size) {
        if (!skipped && e < entering_size && entering[e] == excluded) {
            skipped = true;
            ++e;
            continue;
        }
        output.push_back(
            (e >= entering_size || (b < base.size() && base[b] <= entering[e])) ? base[b++]
                                                                                : entering[e++]);
    }
    if (!skipped) {
        throw std::logic_error("Profile merge: excluded edge not found.");
    }
}

// Sorting the p distances of an entering vertex. For p = 20, a frequent and
// expensive case, Batcher's odd-even merge sort on 32 wires is used; wires
// 20..31 act as +infinity, so their comparators are omitted.

template <std::size_t A, std::size_t B>
void compare_exchange(Distance* v) noexcept {
    const Distance low = std::min(v[A], v[B]);
    const Distance high = std::max(v[A], v[B]);
    v[A] = low;
    v[B] = high;
}

template <std::size_t I, std::size_t End, std::size_t Gap, std::size_t Stride, std::size_t Width>
void compare_loop(Distance* v) noexcept {
    if constexpr (I < End) {
        if constexpr (I + Gap < Width) {
            compare_exchange<I, I + Gap>(v);
        }
        compare_loop<I + Stride, End, Gap, Stride, Width>(v);
    }
}

template <std::size_t First, std::size_t Count, std::size_t Step, std::size_t Width>
void odd_even_merge(Distance* v) noexcept {
    constexpr std::size_t next = 2 * Step;
    if constexpr (next < Count) {
        odd_even_merge<First, Count, next, Width>(v);
        odd_even_merge<First + Step, Count, next, Width>(v);
        compare_loop<First + Step, First + Count - Step, Step, next, Width>(v);
    } else if constexpr (First + Step < Width) {
        compare_exchange<First, First + Step>(v);
    }
}

template <std::size_t First, std::size_t Count, std::size_t Width>
void odd_even_sort(Distance* v) noexcept {
    if constexpr (Count > 1) {
        odd_even_sort<First, Count / 2, Width>(v);
        odd_even_sort<First + Count / 2, Count / 2, Width>(v);
        odd_even_merge<First, Count, 1, Width>(v);
    }
}

void sort_selected_edges(Distance* values, std::size_t size) {
    if (size == 20) {
        odd_even_sort<0, 32, 20>(values);
    } else {
        std::sort(values, values + size);
    }
}

// Best swap of one scan range. Ranges are combined by value, profile and scan
// position (rank of the leaving position, candidate index), which gives the
// same choice as a serial scan.
struct SwapChoice {
    Distance value = 0;
    std::size_t rank = 0;
    std::size_t index = 0;
    int entering = -1;
    DistanceProfile profile;
};

[[nodiscard]] bool earlier_and_not_worse(const SwapChoice& left, const SwapChoice& right) {
    if (left.value != right.value) {
        return left.value > right.value;
    }
    const int order = compare_profiles(left.profile, right.profile);
    if (order != 0) {
        return order > 0;
    }
    return left.rank < right.rank || (left.rank == right.rank && left.index < right.index);
}

}  // namespace

Solution swap_descent(const Problem& problem, const std::vector<int>& active,
                      std::vector<int> selected, SwapScope scope, bool skip_n1_checked) {
    Scratch& s = scratch;
    const std::size_t p = selected.size();
    const std::size_t profile_width = problem.q_count + p;
    const bool parallel = team_size() > 1;
    const bool parallel_active = parallel && active.size() >= kParallelActive;

    double current = objective(problem, selected);
    auto current_exact = static_cast<Distance>(current);
    DistanceProfile current_profile = distance_profile(problem, selected);

    // Distance cache; after a swap only one column changes.
    if (s.cache.size() < active.size() * p) {
        s.cache.resize(active.size() * p);
    }
    Distance* const cache = s.cache.data();
    const int* const active_data = active.data();
    if (s.nearest.size() < active.size()) {
        s.nearest.resize(active.size());
    }
    NearestTwo* const nearest = s.nearest.data();
    for_each_range(active.size(), parallel_active,
                   [&](std::size_t begin, std::size_t end, std::size_t) {
                       for (std::size_t i = 0; i < p; ++i) {
                           const Distance* const row = problem.row(selected[i]);
                           for (std::size_t a = begin; a < end; ++a) {
                               cache[a * p + i] = row[active_data[a]];
                           }
                       }
                       for (std::size_t a = begin; a < end; ++a) {
                           nearest[a].rebuild(cache + a * p, p);
                       }
                   });
    if (s.profile_without.size() < p) {
        s.profile_without.resize(p);
    }
    bool skip_n1_round = skip_n1_checked && scope == SwapScope::All;
    std::vector<unsigned char> n1_position;   // bottleneck position
    std::vector<unsigned char> n1_candidate;  // admissible without removal
    const std::size_t team = static_cast<std::size_t>(team_size());
    std::vector<SwapChoice> choices(team);

    while (true) {
        s.in_selection.reset(static_cast<std::size_t>(problem.n));
        for (int v : selected) {
            s.in_selection.insert(v);
        }

        s.removable.clear();
        for (std::size_t i = 0; i < p; ++i) {
            if (scope == SwapScope::All ||
                selected_vertex_distance(problem, selected, i) == static_cast<double>(current_exact)) {
                s.removable.push_back(i);
            }
        }

        // Outside vertices that a single swap can admit (one slot per active index).
        if (s.slots.size() < active.size()) {
            s.slots.resize(active.size());
            s.keep.resize(active.size());
        }
        std::fill_n(s.keep.begin(), active.size(), static_cast<unsigned char>(0));
        OutsideCandidate* const slots = s.slots.data();
        unsigned char* const keep = s.keep.data();
        const double* const to_q_distance = problem.distance_to_q.data();
        const VertexMarker& in_selection = s.in_selection;
        for_each_range(
            active.size(), parallel_active, [&](std::size_t begin, std::size_t end, std::size_t) {
                for (std::size_t a = begin; a < end; ++a) {
                    const int v = active_data[a];
                    const auto to_q = static_cast<Distance>(to_q_distance[v]);
                    if (in_selection.contains(v) || to_q < current_exact) {
                        continue;
                    }
                    const NearestTwo& n2 = nearest[a];
                    if (n2.d1 < current_exact) {
                        continue;
                    }
                    OutsideCandidate c;
                    c.vertex = v;
                    c.active_index = static_cast<std::uint32_t>(a);
                    c.nearest = n2.d0;
                    c.second_nearest = n2.d1;
                    c.nearest_position = n2.pos0;
                    if (n2.d0 < current_exact) {
                        c.conflicts = 1;
                        c.conflict_position = n2.pos0;
                    }
                    // N1 inserts only vertices at distance >= f(P) from Q and from all of P.
                    if (scope == SwapScope::All || std::min(to_q, c.nearest) >= current_exact) {
                        slots[a] = c;
                        keep[a] = 1;
                    }
                }
            });
        s.outside.clear();
        for (std::size_t a = 0; a < active.size(); ++a) {
            if (s.keep[a] != 0) {
                s.outside.push_back(s.slots[a]);
            }
        }
        if (skip_n1_round) {
            // The N1 filters for the same selection.
            n1_position.assign(p, 0);
            for (std::size_t i = 0; i < p; ++i) {
                n1_position[i] = selected_vertex_distance(problem, selected, i) ==
                                 static_cast<double>(current_exact);
            }
            n1_candidate.assign(s.outside.size(), 0);
            for (std::size_t index = 0; index < s.outside.size(); ++index) {
                const OutsideCandidate& c = s.outside[index];
                n1_candidate[index] =
                    std::min(static_cast<Distance>(to_q_distance[c.vertex]), c.nearest) >=
                    current_exact;
            }
        }

        // f and profile of the selection without each removable position.
        s.value_without.assign(p, kInf);
        const std::size_t removable_count = s.removable.size();
        for_each_range(removable_count, parallel && removable_count >= 4 && p >= 10,
                       [&](std::size_t begin, std::size_t end, std::size_t) {
                           DistanceProfile edges;
                           DistanceProfile incident;
                           for (std::size_t r = begin; r < end; ++r) {
                               const std::size_t i = s.removable[r];
                               s.value_without[i] = objective_without_position(problem, selected, i);
                               profile_without_position(problem, selected, i, current_profile,
                                                        edges, incident, s.profile_without[i]);
                           }
                       });

        // Sorted distances an entering candidate adds (to Q and to all of P),
        // built on first use. Each candidate index belongs to one scan range,
        // so the memo is race-free.
        if (s.entering_profiles.size() < s.outside.size() * profile_width) {
            s.entering_profiles.resize(s.outside.size() * profile_width);
        }
        s.entering_ready.assign(s.outside.size(), 0);
        const auto entering_profile = [&](std::size_t index, Distance* sort_buffer) {
            Distance* row = s.entering_profiles.data() + index * profile_width;
            if (s.entering_ready[index] == 0) {
                const OutsideCandidate& c = s.outside[index];
                std::copy_n(cache + c.active_index * p, p, sort_buffer);
                sort_selected_edges(sort_buffer, p);
                const Distance* q_row = problem.sorted_q_row(c.vertex);
                std::merge(q_row, q_row + problem.q_count, sort_buffer, sort_buffer + p, row);
                s.entering_ready[index] = 1;
            }
            return static_cast<const Distance*>(row);
        };

        // Best swap: largest f, then best profile, then first in scan order.
        const std::size_t outside_count = s.outside.size();
        const bool parallel_scan = parallel && outside_count * removable_count >= kParallelPairs;
        for (SwapChoice& choice : choices) {
            choice.entering = -1;
        }
        for_each_range(outside_count, parallel_scan, [&](std::size_t begin, std::size_t end,
                                                         std::size_t worker) {
            SwapChoice& choice = choices[worker];
            std::vector<Distance> sort_buffer(p);
            Distance best_value = current_exact;
            const DistanceProfile* best_profile = &current_profile;
            for (std::size_t rank = 0; rank < removable_count; ++rank) {
                const std::size_t i = s.removable[rank];
                const Distance base = s.value_without[i] >= static_cast<double>(kMaxDistance)
                                          ? kMaxDistance
                                          : static_cast<Distance>(s.value_without[i]);
                if (base < best_value) {
                    continue;
                }
                for (std::size_t index = begin; index < end; ++index) {
                    const OutsideCandidate& c = s.outside[index];
                    if (c.conflicts == 1 && c.conflict_position != i) {
                        continue;
                    }
                    if (skip_n1_round && n1_position[i] != 0 && n1_candidate[index] != 0) {
                        continue;  // already rejected by N1
                    }
                    const Distance nearest_remaining =
                        c.nearest_position == i ? c.second_nearest : c.nearest;
                    const Distance value = std::min(
                        {base, static_cast<Distance>(to_q_distance[c.vertex]), nearest_remaining});
                    if (value < best_value) {
                        continue;
                    }
                    const Distance* entering = entering_profile(index, sort_buffer.data());
                    const Distance leaving_edge = cache[c.active_index * p + i];
                    if (value > best_value ||
                        compare_merged(s.profile_without[i], entering, profile_width, leaving_edge,
                                       *best_profile) > 0) {
                        merge_into(s.profile_without[i], entering, profile_width, leaving_edge,
                                   choice.profile);
                        best_profile = &choice.profile;
                        best_value = value;
                        choice.value = value;
                        choice.rank = rank;
                        choice.index = index;
                        choice.entering = c.vertex;
                    }
                }
            }
        });
        const SwapChoice* winner = nullptr;
        for (const SwapChoice& choice : choices) {
            if (choice.entering >= 0 && (winner == nullptr || earlier_and_not_worse(choice, *winner))) {
                winner = &choice;
            }
        }
        if (winner == nullptr) {
            break;
        }
        skip_n1_round = false;

        const std::size_t best_position = s.removable[winner->rank];
        selected[best_position] = winner->entering;
        const Distance* const entering_row = problem.row(winner->entering);
        for_each_range(active.size(), parallel_active,
                       [&](std::size_t begin, std::size_t end, std::size_t) {
                           const auto position = static_cast<std::uint32_t>(best_position);
                           for (std::size_t a = begin; a < end; ++a) {
                               const Distance d = entering_row[active_data[a]];
                               cache[a * p + best_position] = d;
                               if (nearest[a].pos0 == position || nearest[a].pos1 == position) {
                                   nearest[a].rebuild(cache + a * p, p);
                               } else {
                                   nearest[a].insert(d, position);
                               }
                           }
                       });
        current_exact = winner->value;
        current = static_cast<double>(winner->value);
        current_profile = winner->profile;
    }

    std::sort(selected.begin(), selected.end());
    return {std::move(selected), current};
}

}  // namespace cpdp
