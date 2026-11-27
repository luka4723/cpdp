#include "exact_clique.h"

#include "parameters.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace cpdp {
namespace {

using Bitset = std::vector<std::uint64_t>;

void clear_bit(Bitset& bits, int v) {
    bits[static_cast<std::size_t>(v) >> 6U] &= ~(UINT64_C(1) << (static_cast<unsigned>(v) & 63U));
}

// Search for a clique of `size` vertices with greedy-colouring bounds (Tomita
// and Seki's MCQ). Work counts nodes, scanned bitset words and coloured
// vertices, so the outcome under a budget does not depend on the hardware.
class CliqueSearch {
public:
    CliqueSearch(const std::vector<Bitset>& adjacency, int vertex_count, int size,
                 std::uint64_t budget)
        : adjacency_(adjacency),
          words_((static_cast<std::size_t>(vertex_count) + 63U) / 64U),
          size_(size),
          budget_(budget) {}

    bool run(int vertex_count) {
        Bitset all(words_, ~UINT64_C(0));
        if ((static_cast<unsigned>(vertex_count) & 63U) != 0U) {
            all.back() = (UINT64_C(1) << (static_cast<unsigned>(vertex_count) & 63U)) - 1U;
        }
        return expand(std::move(all), 0, kUnknownCount);
    }

    [[nodiscard]] bool exhausted() const { return timed_out_ || work_ >= budget_; }
    [[nodiscard]] std::uint64_t work() const { return work_; }
    [[nodiscard]] const std::vector<int>& clique() const { return clique_; }

private:
    static constexpr std::size_t kUnknownCount = std::numeric_limits<std::size_t>::max();

    [[nodiscard]] bool over_budget() const { return work_ >= budget_; }

    bool any_bit(const Bitset& bits) {
        for (std::uint64_t word : bits) {
            ++work_;
            if (word != 0) {
                return true;
            }
        }
        return false;
    }

    int first_bit(const Bitset& bits) {
        for (std::size_t w = 0; w < bits.size(); ++w) {
            ++work_;
            if (bits[w] != 0) {
                return static_cast<int>(w * 64U + static_cast<std::size_t>(std::countr_zero(bits[w])));
            }
        }
        return -1;
    }

    std::size_t count_bits(const Bitset& bits) {
        work_ += bits.size();
        std::size_t total = 0;
        for (std::uint64_t word : bits) {
            total += static_cast<std::size_t>(std::popcount(word));
        }
        return total;
    }

    bool expand(Bitset candidates, int depth, std::size_t known_count) {
        ++work_;
        if (over_budget()) {
            timed_out_ = true;
            return false;
        }
        const int need = size_ - depth;
        const std::size_t count = known_count == kUnknownCount ? count_bits(candidates) : known_count;
        if (over_budget()) {
            timed_out_ = true;
            return false;
        }
        if (count < static_cast<std::size_t>(need)) {
            return false;
        }

        // Greedy sequential colouring: colour classes are independent sets, so
        // depth + colour bounds the clique size reachable from a vertex.
        std::vector<int> order;
        std::vector<int> colour_of;
        order.reserve(count);
        colour_of.reserve(count);
        Bitset uncoloured = candidates;
        int colour = 0;
        while (any_bit(uncoloured)) {
            if (over_budget()) {
                timed_out_ = true;
                return false;
            }
            ++colour;
            Bitset available = uncoloured;
            while (any_bit(available)) {
                const int v = first_bit(available);
                work_ += 1 + 2 * static_cast<std::uint64_t>(words_);
                order.push_back(v);
                colour_of.push_back(colour);
                clear_bit(uncoloured, v);
                clear_bit(available, v);
                for (std::size_t w = 0; w < words_; ++w) {
                    available[w] &= uncoloured[w] & ~adjacency_[static_cast<std::size_t>(v)][w];
                }
                if (over_budget()) {
                    timed_out_ = true;
                    return false;
                }
            }
        }

        // Branch in decreasing colour order.
        for (std::size_t index = order.size(); index-- > 0;) {
            if (depth + colour_of[index] < size_) {
                return false;
            }
            const int v = order[index];
            stack_.push_back(v);
            if (depth + 1 == size_) {
                clique_ = stack_;
                return true;
            }
            Bitset next(words_);
            work_ += words_;
            for (std::size_t w = 0; w < words_; ++w) {
                next[w] = candidates[w] & adjacency_[static_cast<std::size_t>(v)][w];
            }
            const std::size_t next_count = count_bits(next);
            if (over_budget()) {
                stack_.pop_back();
                timed_out_ = true;
                return false;
            }
            if (next_count >= static_cast<std::size_t>(size_ - depth - 1) &&
                expand(std::move(next), depth + 1, next_count)) {
                return true;
            }
            stack_.pop_back();
            if (timed_out_) {
                return false;
            }
            clear_bit(candidates, v);
        }
        return false;
    }

    const std::vector<Bitset>& adjacency_;
    std::size_t words_;
    int size_;
    std::uint64_t budget_;
    std::uint64_t work_ = 0;
    bool timed_out_ = false;
    std::vector<int> stack_;
    std::vector<int> clique_;
};

void verify_witness(const Problem& problem, const std::vector<int>& vertices,
                    const Solution& witness, double target) {
    std::vector<int> sorted = witness.selected;
    std::sort(sorted.begin(), sorted.end());
    const bool distinct = std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end();
    const bool size_ok = sorted.size() == static_cast<std::size_t>(problem.p);
    const bool value_ok = witness.value + kEps >= target;
    const bool members_ok = std::all_of(sorted.begin(), sorted.end(), [&](int v) {
        return std::find(vertices.begin(), vertices.end(), v) != vertices.end();
    });
    if (!(distinct && size_ok && value_ok && members_ok)) {
        throw std::logic_error("Exact clique search returned an invalid witness.");
    }
}

}  // namespace

TargetDecision decide_target(const Problem& problem, const std::vector<int>& active,
                             double target, std::uint64_t work_budget) {
    TargetDecision decision;

    if (std::isfinite(problem.q_internal_min) && problem.q_internal_min + kEps < target) {
        decision.outcome = TargetDecision::Outcome::Infeasible;
        return decision;
    }
    const std::vector<int> vertices = q_compatible(problem, target, active);
    if (vertices.size() < static_cast<std::size_t>(problem.p)) {
        decision.outcome = TargetDecision::Outcome::Infeasible;
        return decision;
    }
    if (vertices.size() > static_cast<std::size_t>(params::exact_max_vertices)) {
        decision.outcome = TargetDecision::Outcome::Unknown;
        return decision;
    }

    // G_t (building it is not counted as work).
    const int count = static_cast<int>(vertices.size());
    const std::size_t words = (vertices.size() + 63U) / 64U;
    std::vector<Bitset> adjacency(vertices.size(), Bitset(words, 0));
    for (int i = 0; i < count; ++i) {
        const Distance* const row = problem.row(vertices[static_cast<std::size_t>(i)]);
        for (int j = i + 1; j < count; ++j) {
            if (static_cast<double>(row[vertices[static_cast<std::size_t>(j)]]) + kEps >= target) {
                adjacency[static_cast<std::size_t>(i)][static_cast<std::size_t>(j) >> 6U] |=
                    UINT64_C(1) << (static_cast<unsigned>(j) & 63U);
                adjacency[static_cast<std::size_t>(j)][static_cast<std::size_t>(i) >> 6U] |=
                    UINT64_C(1) << (static_cast<unsigned>(i) & 63U);
            }
        }
    }

    CliqueSearch search(adjacency, count, problem.p, work_budget);
    const bool found = search.run(count);
    decision.work = search.work();
    if (found) {
        for (int local : search.clique()) {
            decision.witness.selected.push_back(vertices[static_cast<std::size_t>(local)]);
        }
        decision.witness.value = reduced_objective(problem, decision.witness.selected);
        verify_witness(problem, vertices, decision.witness, target);
        decision.outcome = TargetDecision::Outcome::Feasible;
    } else if (search.exhausted()) {
        decision.outcome = TargetDecision::Outcome::Unknown;
    } else {
        decision.outcome = TargetDecision::Outcome::Infeasible;
    }
    return decision;
}

}  // namespace cpdp
