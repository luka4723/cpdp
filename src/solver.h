#pragma once

#include "instance.h"
#include "parameters.h"
#include "problem.h"

#include <cstddef>
#include <cstdint>

namespace cpdp {

struct SolverConfig {
    std::uint64_t seed = 42;
    int iterations = params::max_iterations;
    long long time_limit_ms = 0;  // 0 = no limit
    int threads = 8;
    // Ablation switches; the defaults are the published configuration.
    bool use_ttcs = true;                   // false: stop at the first stagnation
    int ttcs_starts = params::ttcs_starts;  // K
    bool plateau_reset = true;              // Accept() also takes an equal value with a better profile
};

enum class StopReason {
    ExactCertificate,  // ExactTest proved the incumbent optimal
    QCap,              // the incumbent reached d(Q, Q)
    TimeLimit,
    TtcsFailed,        // stagnation and TTCS failed
    IterationLimit
};

[[nodiscard]] const char* to_string(StopReason reason);

struct SolveStats {
    StopReason stop_reason = StopReason::IterationLimit;
    int iterations = 0;
    int stagnation_limit = 0;
    std::size_t initial_active_candidates = 0;
    std::size_t final_active_candidates = 0;
    std::size_t exact_ladder_steps = 0;  // p-clique decisions made by ExactTest
    std::size_t exact_commits = 0;       // ExactTest calls whose solution became the incumbent
    std::size_t plateau_accepts = 0;
    std::size_t ttcs_calls = 0;
    std::size_t ttcs_successes = 0;
    double ttcs_total_gain = 0.0;
    std::uint64_t ttcs_work = 0;
    double time_ttcs_ms = 0.0;
    double time_solver_ms = 0.0;  // without reading the instance
};

struct SolveResult {
    Solution best;
    SolveStats stats;
};

// Algorithm 1 of the paper. Without a time limit the result depends only on
// the instance and config.seed, not on config.threads.
[[nodiscard]] SolveResult solve(const Instance& instance, const SolverConfig& config);

}  // namespace cpdp
