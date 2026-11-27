#pragma once

#include <cstddef>
#include <functional>
#include <memory>

namespace cpdp {

// Deterministic data parallelism. Each solve() owns one thread team; kernels
// split [0, count) into equal contiguous ranges, write to per-index slots and
// the caller combines the slots in index order, so results do not depend on
// the number of threads.

// f(begin, end, worker_index)
using RangeFunction = std::function<void(std::size_t, std::size_t, std::size_t)>;

// Size of the active team, or 1 without a team. Only meaningful on the thread
// that created the team (worker threads see 1). Kernels must not nest.
[[nodiscard]] int team_size();

void run_on_team(std::size_t count, const RangeFunction& f);

// Runs f over [0, count), serially unless `parallel` is set and a team exists.
template <class F>
void for_each_range(std::size_t count, bool parallel, F&& f) {
    if (count == 0) {
        return;
    }
    if (parallel && team_size() > 1) {
        run_on_team(count, RangeFunction(std::ref(f)));
    } else {
        f(std::size_t{0}, count, std::size_t{0});
    }
}

class ThreadTeam;

// Creates the thread team of the current solve() and removes it on exit.
class TeamScope {
public:
    explicit TeamScope(int threads);
    ~TeamScope();
    TeamScope(const TeamScope&) = delete;
    TeamScope& operator=(const TeamScope&) = delete;

private:
    std::unique_ptr<ThreadTeam> team_;
};

}  // namespace cpdp
