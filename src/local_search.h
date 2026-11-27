#pragma once

#include "problem.h"

#include <vector>

namespace cpdp {

enum class SwapScope {
    Bottleneck,  // N1: only bottleneck vertices leave
    All          // N2: any selected vertex leaves
};

// Best-improvement 1-swap descent over `active` (SwapDescent in N1 or N2).
// A swap is accepted if it increases f, or keeps f and improves the profile.
// Returns a sorted selection.
//
// skip_n1_checked (N2 only): the caller guarantees that `selected` is N1-optimal,
// so the first round skips the swaps N1 has already evaluated. The result is
// the same.
[[nodiscard]] Solution swap_descent(const Problem& problem, const std::vector<int>& active,
                                    std::vector<int> selected, SwapScope scope,
                                    bool skip_n1_checked = false);

}  // namespace cpdp
