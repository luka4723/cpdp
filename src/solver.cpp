#include "solver.h"

#include "construction.h"
#include "exact_clique.h"
#include "local_search.h"
#include "parallel.h"
#include "ttcs.h"
#include "vns.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cpdp {
namespace {

using Clock = std::chrono::steady_clock;

[[nodiscard]] double milliseconds_since(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

class Search {
public:
    Search(const Instance& instance, const SolverConfig& config)
        : start_(Clock::now()), problem_(instance), config_(config), rng_(config.seed) {}

    SolveResult run() {
        best_ = multi_greedy_start(problem_);
        active_ = problem_.candidates;
        remove_q_dominated(problem_, best_.value, active_);
        stats_.initial_active_candidates = active_.size();
        exact_test();

        const int stagnation_limit =
            std::max(params::stagnation_floor, params::stagnation_per_p * problem_.p);
        stats_.stagnation_limit = stagnation_limit;
        bool ttcs_failed = false;
        while (stats_.iterations < config_.iterations && !should_stop()) {
            ++stats_.iterations;
            const double before = best_.value;
            plateau_this_iteration_ = false;

            // The GRASP solution is N1-optimal, and so is the incumbent that
            // replaces it unless ExactTest found a better one.
            Solution candidate = grasp_swap_descent();
            bool start_n1_optimal = true;
            if (accept(candidate)) {
                start_n1_optimal = best_.selected == candidate.selected;
                candidate = best_;
            }
            if (should_stop()) {
                break;
            }
            gvns(std::move(candidate), start_n1_optimal);

            const bool improved = best_.value > before + kEps || plateau_this_iteration_;
            stagnation_ = improved ? 0 : stagnation_ + 1;
            if (stagnation_ < stagnation_limit || should_stop()) {
                continue;
            }
            if (config_.use_ttcs && ttcs()) {
                continue;
            }
            ttcs_failed = true;
            break;
        }

        stats_.stop_reason = stop_reason(ttcs_failed);
        stats_.final_active_candidates = active_.size();
        if (!approximately_equal(best_.value, reduced_objective(problem_, best_.selected))) {
            throw std::logic_error("Internal error: objective mismatch.");
        }
        SolveResult result{best_, stats_};
        result.stats.time_solver_ms = milliseconds_since(start_);
        return result;
    }

private:
    [[nodiscard]] bool time_expired() const {
        return config_.time_limit_ms > 0 &&
               std::chrono::duration_cast<std::chrono::milliseconds>(Clock::now() - start_).count() >=
                   config_.time_limit_ms;
    }

    [[nodiscard]] bool should_stop() const {
        return certified_ || time_expired() || reaches_q_cap(problem_, best_);
    }

    // Accept(P): a greater value becomes the incumbent, followed by the
    // reduction of A and ExactTest; with plateau reset, so does an equal value
    // with a better profile (no reduction or test, as both depend only on f).
    bool accept(const Solution& candidate) {
        if (candidate.value > best_.value + kEps) {
            best_ = candidate;
            remove_q_dominated(problem_, best_.value, active_);
            exact_test();
            return true;
        }
        if (!config_.plateau_reset || !improves(problem_, candidate, best_)) {
            return false;
        }
        best_ = candidate;
        ++stats_.plateau_accepts;
        plateau_this_iteration_ = true;
        return true;
    }

    // ExactTest(): decides "is there a solution of value >= f + 1?" for the
    // incumbent and repeats from every YES; NO proves optimality. Each decision
    // has its own budget, all decisions of a call share exact_call_budget.
    void exact_test() {
        if (should_stop()) {
            return;
        }
        Solution rung = best_;
        std::uint64_t work = 0;
        while (!should_stop() && work < params::exact_call_budget) {
            const std::uint64_t budget =
                std::min(params::exact_iteration_budget, params::exact_call_budget - work);
            const double target = std::floor(rung.value + kEps) + 1.0;
            TargetDecision decision = decide_target(problem_, active_, target, budget);
            work += decision.work;
            ++stats_.exact_ladder_steps;

            if (decision.outcome == TargetDecision::Outcome::Feasible) {
                if (decision.witness.value <= rung.value + kEps) {
                    throw std::logic_error("Exact solution does not improve its rung.");
                }
                rung = std::move(decision.witness);
                continue;
            }
            if (decision.outcome == TargetDecision::Outcome::Infeasible) {
                certified_ = true;
            }
            break;
        }
        if (rung.value > best_.value + kEps) {
            best_ = std::move(rung);
            ++stats_.exact_commits;
            if (!certified_) {
                remove_q_dominated(problem_, best_.value, active_);
            }
        }
    }

    [[nodiscard]] Solution grasp_swap_descent() {
        std::vector<int> constructed = grasp(problem_, active_, params::grasp_alpha, rng_);
        return swap_descent(problem_, active_, std::move(constructed), SwapScope::Bottleneck);
    }

    // GVNS(P): one pass over k = 1..k_max; k restarts at 1 after an improvement.
    void gvns(Solution start, bool start_n1_optimal) {
        const int p = problem_.p;
        const int kmax = std::min(p, std::max(params::kmax_floor, (3 * p + 9) / 10));

        Solution current = variable_neighborhood_descent(problem_, active_, std::move(start),
                                                         start_n1_optimal, known_, rng_);
        if (accept(current)) {
            current = best_;
        }
        int k = 1;
        while (k <= kmax && !should_stop()) {
            Solution candidate = variable_neighborhood_descent(
                problem_, active_, shake(problem_, active_, current, k, rng_),
                /*start_n1_optimal=*/false, known_, rng_);
            if (improves(problem_, candidate, current)) {
                current = std::move(candidate);
                if (accept(current)) {
                    current = best_;
                }
                k = 1;
            } else {
                ++k;
            }
        }
    }

    bool ttcs() {
        if (should_stop()) {
            return false;
        }
        const auto started = Clock::now();
        const double before = best_.value;
        TtcsResult result = target_threshold_clique_search(
            problem_, active_, best_, rng_, [this] { return should_stop(); },
            config_.ttcs_starts);
        ++stats_.ttcs_calls;
        stats_.ttcs_work += result.work;
        stats_.time_ttcs_ms += milliseconds_since(started);
        if (!result.success) {
            return false;
        }
        if (!accept(result.solution)) {
            throw std::logic_error("TTCS reported a non-improving solution.");
        }
        ++stats_.ttcs_successes;
        stats_.ttcs_total_gain += best_.value - before;
        stagnation_ = 0;
        return true;
    }

    [[nodiscard]] StopReason stop_reason(bool ttcs_failed) const {
        if (certified_) return StopReason::ExactCertificate;
        if (reaches_q_cap(problem_, best_)) return StopReason::QCap;
        if (time_expired()) return StopReason::TimeLimit;
        if (ttcs_failed) return StopReason::TtcsFailed;
        return StopReason::IterationLimit;
    }

    Clock::time_point start_;
    Problem problem_;
    const SolverConfig& config_;
    std::mt19937_64 rng_;      // the only random stream of the run
    Solution best_;            // incumbent P*
    std::vector<int> active_;  // active candidate set A
    KnownOptima known_;
    bool certified_ = false;   // optimality of the incumbent is proved
    int stagnation_ = 0;
    bool plateau_this_iteration_ = false;
    SolveStats stats_;
};

}  // namespace

const char* to_string(StopReason reason) {
    switch (reason) {
        case StopReason::ExactCertificate: return "exact_certificate";
        case StopReason::QCap: return "fixed_q_cap";
        case StopReason::TimeLimit: return "time_limit";
        case StopReason::TtcsFailed: return "rescue_exhausted";
        case StopReason::IterationLimit: return "iteration_limit";
    }
    return "unknown";
}

SolveResult solve(const Instance& instance, const SolverConfig& config) {
    if (config.threads < 1 || config.iterations < 1 || config.time_limit_ms < 0) {
        throw std::invalid_argument("Threads and iterations must be positive, time limit >= 0.");
    }
    if (instance.p < 1) {
        throw std::invalid_argument("Instance p must be positive.");
    }
    if (config.ttcs_starts < 1) {
        throw std::invalid_argument("TTCS needs at least one start.");
    }
    TeamScope team(config.threads);
    return Search(instance, config).run();
}

}  // namespace cpdp
