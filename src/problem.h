#pragma once

#include "instance.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace cpdp {

inline constexpr double kEps = 1e-9;
inline constexpr double kInf = std::numeric_limits<double>::infinity();

using Distance = Instance::Distance;

// P: p vertices outside Q. `value` is f(P), the smallest distance in P u Q.
struct Solution {
    std::vector<int> selected;
    double value = -kInf;
};

// The instance and the quantities derived from Q.
struct Problem {
    explicit Problem(const Instance& instance);

    const Instance& instance;
    int n = 0;
    int p = 0;
    std::vector<int> candidates;          // R = V \ Q, increasing
    std::vector<double> distance_to_q;    // d(v, Q)
    double q_internal_min = kInf;         // d(Q, Q), an upper bound on f
    std::vector<Distance> sorted_distances_to_q;  // per vertex, its |Q| distances to Q, sorted
    std::size_t q_count = 0;

    [[nodiscard]] double distance(int u, int v) const noexcept { return instance.distance(u, v); }
    [[nodiscard]] Distance raw_distance(int u, int v) const noexcept {
        return instance.raw_distance(u, v);
    }
    [[nodiscard]] const Distance* row(int u) const noexcept { return instance.row(u); }
    [[nodiscard]] const Distance* sorted_q_row(int v) const noexcept {
        return sorted_distances_to_q.data() + static_cast<std::size_t>(v) * q_count;
    }
};

[[nodiscard]] inline bool approximately_equal(double a, double b) {
    const double scale = std::max({1.0, std::abs(a), std::abs(b)});
    return std::abs(a - b) <= kEps * scale;
}

// f(P).
[[nodiscard]] double objective(const Problem& problem, const std::vector<int>& selected);

// f(P) computed independently, as the p-dispersion value under the reduced
// distance D'(i, j) = min(D(i, j), d(i, Q), d(j, Q), d(Q, Q)) of Cherkesly and Contardo.
[[nodiscard]] double reduced_objective(const Problem& problem, const std::vector<int>& selected);

// min(d(v, Q), distances from v = selected[position] to the other selected vertices).
[[nodiscard]] double selected_vertex_distance(const Problem& problem,
                                              const std::vector<int>& selected,
                                              std::size_t position);

// f of the selection without selected[skipped].
[[nodiscard]] double objective_without_position(const Problem& problem,
                                                const std::vector<int>& selected,
                                                std::size_t skipped);

// Positions of the bottleneck vertices B(P).
[[nodiscard]] std::vector<std::size_t> bottleneck_positions(const Problem& problem,
                                                            const Solution& solution);

// f(P) = d(Q, Q): no solution can be better.
[[nodiscard]] bool reaches_q_cap(const Problem& problem, const Solution& solution);

// Removes every v with d(v, Q) < threshold: such a vertex cannot be part of a
// solution of value >= threshold (Cherkesly and Contardo, Proposition 1).
void remove_q_dominated(const Problem& problem, double threshold, std::vector<int>& vertices);
[[nodiscard]] std::vector<int> q_compatible(const Problem& problem, double threshold,
                                            const std::vector<int>& vertices);

// Profile: all pairwise distances of P u Q in increasing order, compared
// lexicographically (larger is better). Its first entry is f(P), so a better
// profile never has a smaller objective.
using DistanceProfile = std::vector<Distance>;

[[nodiscard]] DistanceProfile distance_profile(const Problem& problem,
                                               const std::vector<int>& selected);

// 1 if left is better, -1 if right is better, 0 if equal.
[[nodiscard]] int compare_profiles(const DistanceProfile& left, const DistanceProfile& right);

// Greater objective, or the same objective and a better profile.
[[nodiscard]] bool improves(const Problem& problem, const Solution& candidate,
                            const Solution& incumbent);

// improves(), with ties broken by the vertex list (a strict total order).
[[nodiscard]] bool quality_better(const Problem& problem, const Solution& left,
                                  const Solution& right);

// Vertex set with constant-time clearing.
class VertexMarker {
public:
    void reset(std::size_t n) {
        if (mark_.size() < n) {
            mark_.resize(n, 0U);
        }
        if (++epoch_ == 0U) {
            std::fill(mark_.begin(), mark_.end(), 0U);
            epoch_ = 1U;
        }
    }
    void insert(int vertex) { mark_[static_cast<std::size_t>(vertex)] = epoch_; }
    [[nodiscard]] bool contains(int vertex) const {
        return mark_[static_cast<std::size_t>(vertex)] == epoch_;
    }

private:
    std::vector<std::uint32_t> mark_;
    std::uint32_t epoch_ = 0;
};

}  // namespace cpdp
