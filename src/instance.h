#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace cpdp {

// n vertices with integer distances, the fixed set Q and the number p of vertices to add.
struct Instance {
    using Distance = std::uint32_t;

    int n = 0;
    int p = 0;
    std::vector<int> q_vertices;
    std::vector<char> is_q;
    std::unique_ptr<Distance[]> distance_matrix;  // row-major n x n

    [[nodiscard]] const Distance* row(int from) const noexcept {
        return distance_matrix.get() + static_cast<std::size_t>(from) * static_cast<std::size_t>(n);
    }

    [[nodiscard]] Distance raw_distance(int from, int to) const noexcept {
        return row(from)[to];
    }

    [[nodiscard]] double distance(int from, int to) const noexcept {
        return static_cast<double>(raw_distance(from, to));
    }

    void set_distance(int from, int to, Distance value) noexcept {
        distance_matrix[static_cast<std::size_t>(from) *
                            static_cast<std::size_t>(n) +
                        static_cast<std::size_t>(to)] = value;
    }
};

// Reads a distance matrix, an edge list or a coordinate file (format detected
// from the header, see README.md). `threads` is used only to compute distances
// from coordinates.
[[nodiscard]] Instance read_instance(const std::string& path, int threads);

}  // namespace cpdp
