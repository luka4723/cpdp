#pragma once

#include <cstdint>

// Parameters of the published configuration (Table 1 of the paper).
namespace cpdp::params {

// Main loop. Stagnation threshold: max(25, 2p) iterations without progress.
inline constexpr int max_iterations = 500;
inline constexpr int stagnation_floor = 25;
inline constexpr int stagnation_per_p = 2;

// MultiGreedyStart: max(2, ceil(sqrt(p))) starting vertices.
inline constexpr int greedy_starts_floor = 2;

// GRASP.
inline constexpr double grasp_alpha = 0.2;

// GVNS: k_max = min(p, max(6, ceil(0.3p))); N3 samples 64 leaving pairs per round.
inline constexpr int kmax_floor = 6;
inline constexpr int n3_pair_samples = 64;

// ExactTest. Budgets in deterministic branch-and-bound operations.
inline constexpr std::uint64_t exact_iteration_budget = 15'000'000;
inline constexpr std::uint64_t exact_call_budget = 45'000'000;
inline constexpr int exact_max_vertices = 5000;

// TTCS. Budget per start in distance evaluations. Perturbation sizes grow from
// 0.2p to 0.8p.
inline constexpr int ttcs_starts = 15;  // K
inline constexpr int ttcs_min_perturbation = 4;
inline constexpr std::uint64_t ttcs_start_budget = 25'000'000;

// TabuSearch: shortlist max(512, 32p), tenure max(2, ceil(sqrt(p))), shortlist
// rebuilt after max(8, 2p) moves without improvement, 4 random swaps at every
// second rebuild.
inline constexpr int tabu_shortlist_floor = 512;
inline constexpr int tabu_shortlist_per_p = 32;
inline constexpr int tabu_tenure_floor = 2;
inline constexpr int tabu_rebuild_floor = 8;
inline constexpr int tabu_rebuild_per_p = 2;
inline constexpr int tabu_perturbation = 4;

}  // namespace cpdp::params
