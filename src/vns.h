#pragma once

#include "problem.h"

#include <cstdint>
#include <random>
#include <unordered_map>
#include <vector>

namespace cpdp {

// Selections known to be N1- and N2-optimal (end points of completed VND
// calls), so that VND can skip N1 and N2 on them. Bounded: stops growing when full.
class KnownOptima {
public:
    static constexpr std::size_t kCapacity = 1U << 16;
    [[nodiscard]] bool contains(const std::vector<int>& sorted_selection) const;
    void insert(const std::vector<int>& sorted_selection);

private:
    std::unordered_multimap<std::uint64_t, std::vector<int>> map_;
};

// VND(P) over N1 and N2 (swap_descent) and the sampled N3 descent; restarts
// at N1 after every improvement and stops when N3 fails. Descents that cannot
// improve are skipped, which changes neither the result nor the random stream.
// start_n1_optimal: the caller guarantees that `current` is N1-optimal.
[[nodiscard]] Solution variable_neighborhood_descent(const Problem& problem,
                                                     const std::vector<int>& active,
                                                     Solution current, bool start_n1_optimal,
                                                     KnownOptima& known, std::mt19937_64& rng);

// Shake(P, k): replaces one random bottleneck vertex and k - 1 other random
// vertices by k random vertices of A \ P.
[[nodiscard]] Solution shake(const Problem& problem, const std::vector<int>& active,
                             const Solution& incumbent, int k, std::mt19937_64& rng);

}  // namespace cpdp
