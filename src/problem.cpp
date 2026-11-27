#include "problem.h"

#include <algorithm>
#include <cmath>

namespace cpdp {

Problem::Problem(const Instance& source)
    : instance(source), n(source.n), p(source.p), q_count(source.q_vertices.size()) {
    for (int v = 0; v < n; ++v) {
        if (!instance.is_q[static_cast<std::size_t>(v)]) {
            candidates.push_back(v);
        }
    }
    distance_to_q.assign(static_cast<std::size_t>(n), kInf);
    sorted_distances_to_q.resize(static_cast<std::size_t>(n) * q_count);
    for (int v = 0; v < n; ++v) {
        Distance* row = sorted_distances_to_q.data() + static_cast<std::size_t>(v) * q_count;
        double nearest = kInf;
        for (std::size_t i = 0; i < q_count; ++i) {
            row[i] = instance.raw_distance(v, instance.q_vertices[i]);
            nearest = std::min(nearest, static_cast<double>(row[i]));
        }
        distance_to_q[static_cast<std::size_t>(v)] = nearest;
        std::sort(row, row + q_count);
    }
    for (std::size_t i = 0; i < q_count; ++i) {
        for (std::size_t j = i + 1; j < q_count; ++j) {
            q_internal_min = std::min(
                q_internal_min, instance.distance(instance.q_vertices[i], instance.q_vertices[j]));
        }
    }
}

double objective(const Problem& problem, const std::vector<int>& selected) {
    double value = problem.q_internal_min;
    for (int v : selected) {
        value = std::min(value, problem.distance_to_q[static_cast<std::size_t>(v)]);
    }
    for (std::size_t i = 0; i < selected.size(); ++i) {
        for (std::size_t j = i + 1; j < selected.size(); ++j) {
            value = std::min(value, problem.distance(selected[i], selected[j]));
        }
    }
    return value;
}

double reduced_objective(const Problem& problem, const std::vector<int>& selected) {
    if (selected.size() < 2) {
        return objective(problem, selected);
    }
    double value = kInf;
    for (std::size_t i = 0; i < selected.size(); ++i) {
        for (std::size_t j = i + 1; j < selected.size(); ++j) {
            const int a = selected[i];
            const int b = selected[j];
            value = std::min({value, problem.distance(a, b),
                              problem.distance_to_q[static_cast<std::size_t>(a)],
                              problem.distance_to_q[static_cast<std::size_t>(b)],
                              problem.q_internal_min});
        }
    }
    return value;
}

double selected_vertex_distance(const Problem& problem, const std::vector<int>& selected,
                                std::size_t position) {
    const int vertex = selected[position];
    double value = problem.distance_to_q[static_cast<std::size_t>(vertex)];
    for (std::size_t j = 0; j < selected.size(); ++j) {
        if (j != position) {
            value = std::min(value, problem.distance(vertex, selected[j]));
        }
    }
    return value;
}

double objective_without_position(const Problem& problem, const std::vector<int>& selected,
                                  std::size_t skipped) {
    double value = problem.q_internal_min;
    for (std::size_t i = 0; i < selected.size(); ++i) {
        if (i != skipped) {
            value = std::min(value, problem.distance_to_q[static_cast<std::size_t>(selected[i])]);
        }
    }
    for (std::size_t i = 0; i < selected.size(); ++i) {
        if (i == skipped) {
            continue;
        }
        for (std::size_t j = i + 1; j < selected.size(); ++j) {
            if (j != skipped) {
                value = std::min(value, problem.distance(selected[i], selected[j]));
            }
        }
    }
    return value;
}

std::vector<std::size_t> bottleneck_positions(const Problem& problem, const Solution& solution) {
    std::vector<std::size_t> positions;
    for (std::size_t i = 0; i < solution.selected.size(); ++i) {
        if (approximately_equal(selected_vertex_distance(problem, solution.selected, i),
                                solution.value)) {
            positions.push_back(i);
        }
    }
    return positions;
}

bool reaches_q_cap(const Problem& problem, const Solution& solution) {
    return std::isfinite(problem.q_internal_min) &&
           solution.value + kEps >= problem.q_internal_min;
}

void remove_q_dominated(const Problem& problem, double threshold, std::vector<int>& vertices) {
    std::erase_if(vertices, [&](int v) {
        return problem.distance_to_q[static_cast<std::size_t>(v)] + kEps < threshold;
    });
}

std::vector<int> q_compatible(const Problem& problem, double threshold,
                              const std::vector<int>& vertices) {
    std::vector<int> result = vertices;
    remove_q_dominated(problem, threshold, result);
    return result;
}

DistanceProfile distance_profile(const Problem& problem, const std::vector<int>& selected) {
    const std::vector<int>& q = problem.instance.q_vertices;
    const std::size_t total = q.size() + selected.size();
    DistanceProfile profile;
    profile.reserve(total * (total - 1) / 2);
    for (std::size_t i = 0; i < q.size(); ++i) {
        for (std::size_t j = i + 1; j < q.size(); ++j) {
            profile.push_back(problem.raw_distance(q[i], q[j]));
        }
        for (int v : selected) {
            profile.push_back(problem.raw_distance(q[i], v));
        }
    }
    for (std::size_t i = 0; i < selected.size(); ++i) {
        for (std::size_t j = i + 1; j < selected.size(); ++j) {
            profile.push_back(problem.raw_distance(selected[i], selected[j]));
        }
    }
    std::sort(profile.begin(), profile.end());
    return profile;
}

int compare_profiles(const DistanceProfile& left, const DistanceProfile& right) {
    const std::size_t common = std::min(left.size(), right.size());
    for (std::size_t i = 0; i < common; ++i) {
        if (left[i] != right[i]) {
            return left[i] > right[i] ? 1 : -1;
        }
    }
    if (left.size() == right.size()) {
        return 0;
    }
    return left.size() > right.size() ? 1 : -1;
}

bool improves(const Problem& problem, const Solution& candidate, const Solution& incumbent) {
    if (candidate.value > incumbent.value + kEps) {
        return true;
    }
    if (!approximately_equal(candidate.value, incumbent.value)) {
        return false;
    }
    return compare_profiles(distance_profile(problem, candidate.selected),
                            distance_profile(problem, incumbent.selected)) > 0;
}

bool quality_better(const Problem& problem, const Solution& left, const Solution& right) {
    if (improves(problem, left, right)) {
        return true;
    }
    if (improves(problem, right, left)) {
        return false;
    }
    return left.selected < right.selected;
}

}  // namespace cpdp
