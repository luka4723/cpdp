#pragma once

#include "problem.h"

#include <cstdint>
#include <functional>
#include <random>
#include <vector>

namespace cpdp {

struct TtcsResult {
    bool success = false;
    Solution solution;       // valid when success
    std::uint64_t work = 0;  // distance evaluations
};

// TTCS(A, P*, t, K) with t = f(P*) + 1: looks for a p-clique in G_t, i.e. a
// selection without conflicts, by running TabuSearch from P* and from K - 1
// perturbed copies of it. The starts run in parallel, each with its own random
// stream and budget; the successful start with the smallest index wins, so the
// result does not depend on the number of threads.
[[nodiscard]] TtcsResult target_threshold_clique_search(const Problem& problem,
                                                        const std::vector<int>& active,
                                                        const Solution& incumbent,
                                                        std::mt19937_64& rng,
                                                        const std::function<bool()>& should_stop,
                                                        int start_count);

}  // namespace cpdp
