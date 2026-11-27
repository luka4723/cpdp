#include "construction.h"

#include "parallel.h"
#include "parameters.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cpdp {
namespace {

// g(v) = min(d(v, Q), min over u in partial of d(v, u)).
[[nodiscard]] double separation(const Problem& problem, int candidate,
                                const std::vector<int>& partial) {
    double value = problem.distance_to_q[static_cast<std::size_t>(candidate)];
    for (int chosen : partial) {
        value = std::min(value, problem.distance(candidate, chosen));
    }
    return value;
}

// Larger value first; ties go to the smaller vertex index.
[[nodiscard]] bool better_choice(double value, int vertex, double best_value, int best_vertex) {
    return value > best_value + kEps ||
           (approximately_equal(value, best_value) && (best_vertex < 0 || vertex < best_vertex));
}

[[nodiscard]] std::vector<int> starting_vertices(const Problem& problem) {
    const int requested = std::min(
        static_cast<int>(problem.candidates.size()),
        std::max(params::greedy_starts_floor,
                 static_cast<int>(std::ceil(std::sqrt(static_cast<double>(problem.p))))));
    std::vector<int> starts;

    int first = -1;
    for (int v : problem.candidates) {
        const double value = problem.distance_to_q[static_cast<std::size_t>(v)];
        if (first < 0 ||
            better_choice(value, v, problem.distance_to_q[static_cast<std::size_t>(first)],
                          first)) {
            first = v;
        }
    }
    if (first < 0) {
        return starts;
    }
    starts.push_back(first);

    while (static_cast<int>(starts.size()) < requested) {
        int chosen = -1;
        double chosen_value = -kInf;
        for (int v : problem.candidates) {
            if (std::find(starts.begin(), starts.end(), v) != starts.end()) {
                continue;
            }
            const double value = separation(problem, v, starts);
            if (better_choice(value, v, chosen_value, chosen)) {
                chosen = v;
                chosen_value = value;
            }
        }
        if (chosen < 0) {
            break;
        }
        starts.push_back(chosen);
    }
    return starts;
}

[[nodiscard]] Solution greedy_from(const Problem& problem, int start) {
    Solution solution;
    solution.selected.push_back(start);
    std::vector<char> chosen(static_cast<std::size_t>(problem.n), 0);
    chosen[static_cast<std::size_t>(start)] = 1;
    while (static_cast<int>(solution.selected.size()) < problem.p) {
        int best_vertex = -1;
        double best_value = -kInf;
        for (int v : problem.candidates) {
            if (chosen[static_cast<std::size_t>(v)] != 0) {
                continue;
            }
            const double value = separation(problem, v, solution.selected);
            if (better_choice(value, v, best_value, best_vertex)) {
                best_value = value;
                best_vertex = v;
            }
        }
        if (best_vertex < 0) {
            throw std::logic_error("Not enough candidates for the greedy construction.");
        }
        chosen[static_cast<std::size_t>(best_vertex)] = 1;
        solution.selected.push_back(best_vertex);
    }
    std::sort(solution.selected.begin(), solution.selected.end());
    solution.value = objective(problem, solution.selected);
    return solution;
}

}  // namespace

Solution multi_greedy_start(const Problem& problem) {
    const std::vector<int> starts = starting_vertices(problem);
    if (starts.empty()) {
        throw std::logic_error("No candidates available for the greedy construction.");
    }
    std::vector<Solution> solutions(starts.size());
    const bool parallel = starts.size() >= 2 && problem.candidates.size() >= 4096;
    for_each_range(starts.size(), parallel, [&](std::size_t begin, std::size_t end, std::size_t) {
        for (std::size_t i = begin; i < end; ++i) {
            solutions[i] = greedy_from(problem, starts[i]);
        }
    });
    Solution best = solutions.front();
    for (std::size_t i = 1; i < solutions.size(); ++i) {
        if (quality_better(problem, solutions[i], best)) {
            best = solutions[i];
        }
    }
    return best;
}

std::vector<int> grasp(const Problem& problem, const std::vector<int>& active, double alpha,
                       std::mt19937_64& rng) {
    if (static_cast<int>(active.size()) < problem.p) {
        throw std::logic_error("The reduced graph has fewer than p candidates.");
    }
    std::vector<int> remaining = active;
    // value[i] = g(remaining[i]) for the vertices chosen so far, updated incrementally.
    std::vector<double> value;
    value.reserve(remaining.size());
    for (int v : remaining) {
        value.push_back(problem.distance_to_q[static_cast<std::size_t>(v)]);
    }

    std::vector<int> selected;
    selected.reserve(static_cast<std::size_t>(problem.p));
    std::vector<std::size_t> rcl;
    while (static_cast<int>(selected.size()) < problem.p) {
        const auto [lowest, highest] = std::minmax_element(value.begin(), value.end());
        const double threshold = *highest - alpha * (*highest - *lowest);
        rcl.clear();
        for (std::size_t i = 0; i < remaining.size(); ++i) {
            if (value[i] + kEps >= threshold) {
                rcl.push_back(i);
            }
        }
        std::uniform_int_distribution<std::size_t> pick(0, rcl.size() - 1);
        const std::size_t position = rcl[pick(rng)];
        const int chosen = remaining[position];
        selected.push_back(chosen);
        remaining.erase(remaining.begin() + static_cast<std::ptrdiff_t>(position));
        value.erase(value.begin() + static_cast<std::ptrdiff_t>(position));
        for (std::size_t i = 0; i < remaining.size(); ++i) {
            value[i] = std::min(value[i], problem.distance(remaining[i], chosen));
        }
    }
    return selected;
}

}  // namespace cpdp
