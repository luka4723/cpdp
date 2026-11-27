#pragma once

#include "problem.h"

#include <random>
#include <vector>

namespace cpdp {

// MultiGreedyStart(): max(2, ceil(sqrt(p))) starting vertices chosen farthest
// first; from each, the vertex of largest separation g(v) is added until
// |P| = p. Returns the best of these solutions (value, then profile).
[[nodiscard]] Solution multi_greedy_start(const Problem& problem);

// GRASP(A, alpha): in each step one vertex is drawn uniformly from the RCL
// {v : g(v) >= g_max - alpha (g_max - g_min)}.
[[nodiscard]] std::vector<int> grasp(const Problem& problem, const std::vector<int>& active,
                                     double alpha, std::mt19937_64& rng);

}  // namespace cpdp
