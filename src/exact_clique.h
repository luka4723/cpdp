#pragma once

#include "problem.h"

#include <cstdint>
#include <vector>

namespace cpdp {

// One decision of ExactTest: is there a solution of value >= target, i.e. a
// p-clique in the threshold graph G_t on the Q-compatible vertices of `active`?
struct TargetDecision {
    enum class Outcome {
        Infeasible,  // NO: proof that no solution reaches the target
        Feasible,    // YES: `witness` reaches the target
        Unknown      // budget spent or graph too large
    };
    Outcome outcome = Outcome::Unknown;
    Solution witness;
    std::uint64_t work = 0;
};

// `active` may omit only vertices that cannot be in a solution of value >= target.
// Colouring-bounded branch and bound (MCQ style) limited to `work_budget`
// deterministic operations; a witness is verified before it is returned.
[[nodiscard]] TargetDecision decide_target(const Problem& problem, const std::vector<int>& active,
                                           double target, std::uint64_t work_budget);

}  // namespace cpdp
