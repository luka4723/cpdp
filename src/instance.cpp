#include "instance.h"

#include <algorithm>
#include <cmath>
#include <exception>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace cpdp {
namespace {

[[nodiscard]] Instance::Distance checked_distance(double value) {
    if (!std::isfinite(value) || value < 0.0 ||
        value > static_cast<double>(std::numeric_limits<Instance::Distance>::max()) ||
        std::floor(value) != value) {
        throw std::runtime_error(
            "Distances must be nonnegative integers representable as uint32_t.");
    }
    return static_cast<Instance::Distance>(value);
}

// Number of pairs (i, j), i < j, with i < row.
[[nodiscard]] std::size_t pairs_before_row(std::size_t n, std::size_t row) noexcept {
    return row * (2 * n - row - 1) / 2;
}

void read_matrix(std::istream& input, Instance& instance) {
    for (int i = 0; i < instance.n; ++i) {
        for (int j = 0; j < instance.n; ++j) {
            double distance = 0.0;
            if (!(input >> distance)) {
                throw std::runtime_error("The matrix requires n*n readable values.");
            }
            instance.set_distance(i, j, checked_distance(distance));
        }
    }
    for (int i = 0; i < instance.n; ++i) {
        for (int j = i + 1; j < instance.n; ++j) {
            if (instance.raw_distance(i, j) != instance.raw_distance(j, i)) {
                throw std::runtime_error("The distance matrix must be symmetric.");
            }
        }
    }
}

void read_edge_list(std::istream& input, Instance& instance) {
    const auto n = static_cast<std::size_t>(instance.n);
    const std::size_t pair_count = n * (n - 1) / 2;
    std::vector<bool> seen(pair_count, false);
    for (std::size_t row = 0; row < pair_count; ++row) {
        int u = -1;
        int v = -1;
        double distance = 0.0;
        if (!(input >> u >> v >> distance)) {
            throw std::runtime_error("Missing 'u v d' rows in official instance.");
        }
        if (u < 0 || u >= instance.n || v < 0 || v >= instance.n || u == v) {
            throw std::runtime_error("Invalid 'u v d' row in official instance.");
        }
        const int first = std::min(u, v);
        const int second = std::max(u, v);
        const std::size_t index = pairs_before_row(n, static_cast<std::size_t>(first)) +
                                  static_cast<std::size_t>(second - first - 1);
        if (seen[index]) {
            throw std::runtime_error("Each unordered vertex pair must appear exactly once.");
        }
        seen[index] = true;
        const Instance::Distance value = checked_distance(distance);
        instance.set_distance(first, second, value);
        instance.set_distance(second, first, value);
    }
}

// Euclidean distances rounded as in TSPLIB; large instances are filled by
// `threads` workers, each on a block of rows with about the same number of pairs.
void read_coordinates(std::istream& input, Instance& instance, bool ceil_rounding,
                      int threads) {
    struct Point {
        double x = 0.0;
        double y = 0.0;
    };
    std::vector<Point> points(static_cast<std::size_t>(instance.n));
    for (Point& point : points) {
        if (!(input >> point.x >> point.y)) {
            throw std::runtime_error("CPDP_COORD requires n coordinate pairs.");
        }
    }

    const auto n = static_cast<std::size_t>(instance.n);
    for (int i = 0; i < instance.n; ++i) {
        instance.set_distance(i, i, 0U);
    }
    const auto fill_rows = [&](std::size_t first_row, std::size_t last_row) {
        for (std::size_t i = first_row; i < last_row; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
                const double dx = points[i].x - points[j].x;
                const double dy = points[i].y - points[j].y;
                const double root = std::sqrt(dx * dx + dy * dy);
                const double rounded = ceil_rounding ? std::ceil(root) : std::floor(root + 0.5);
                const Instance::Distance value = checked_distance(rounded);
                instance.set_distance(static_cast<int>(i), static_cast<int>(j), value);
                instance.set_distance(static_cast<int>(j), static_cast<int>(i), value);
            }
        }
    };

    const int workers = std::min(threads, instance.n);
    if (workers <= 1 || n < 2048) {
        fill_rows(0, n);
        return;
    }
    std::vector<std::size_t> boundaries(static_cast<std::size_t>(workers) + 1, n);
    boundaries.front() = 0;
    const std::size_t total_pairs = n * (n - 1) / 2;
    for (int worker = 1; worker < workers; ++worker) {
        const std::size_t target = total_pairs * static_cast<std::size_t>(worker) /
                                   static_cast<std::size_t>(workers);
        std::size_t row = 0;
        while (row < n && pairs_before_row(n, row) < target) {
            ++row;
        }
        boundaries[static_cast<std::size_t>(worker)] = row;
    }
    std::vector<std::exception_ptr> errors(static_cast<std::size_t>(workers));
    std::vector<std::thread> pool;
    for (int worker = 0; worker < workers; ++worker) {
        pool.emplace_back([&, worker] {
            try {
                fill_rows(boundaries[static_cast<std::size_t>(worker)],
                          boundaries[static_cast<std::size_t>(worker) + 1]);
            } catch (...) {
                errors[static_cast<std::size_t>(worker)] = std::current_exception();
            }
        });
    }
    for (std::thread& thread : pool) {
        thread.join();
    }
    for (const std::exception_ptr& error : errors) {
        if (error) {
            std::rethrow_exception(error);
        }
    }
}

}  // namespace

Instance read_instance(const std::string& path, int threads) {
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Cannot open instance: " + path);
    }

    enum class Format { Matrix, EdgeList, Coordinates };
    Format format = Format::Matrix;
    bool ceil_rounding = false;
    Instance instance;
    int q = 0;
    int r = -1;

    std::string line;
    if (!std::getline(input, line)) {
        throw std::runtime_error("The instance file is empty.");
    }
    std::istringstream header(line);
    std::string trailing;
    const bool matrix_header =
        static_cast<bool>(header >> instance.n >> instance.p >> q) && !(header >> trailing);

    if (!matrix_header) {
        // The first line is a description; the header follows.
        if (!std::getline(input, line)) {
            throw std::runtime_error("Missing instance header.");
        }
        std::istringstream second(line);
        std::string token;
        second >> token;
        if (token == "CPDP_COORD") {
            std::string rounding;
            if (!(second >> instance.n >> r >> instance.p >> q >> rounding) ||
                (rounding != "ROUND" && rounding != "CEIL")) {
                throw std::runtime_error("Expected header 'CPDP_COORD n r p q ROUND|CEIL'.");
            }
            format = Format::Coordinates;
            ceil_rounding = rounding == "CEIL";
        } else {
            second.clear();
            second.str(line);
            if (!(second >> instance.n >> r >> instance.p >> q)) {
                throw std::runtime_error(
                    "Expected 'n p q', the official 'n r p q' header, or CPDP_COORD.");
            }
            format = Format::EdgeList;
        }
        if (instance.n <= 0 || r < 0 || r > instance.n || instance.n - r != q) {
            throw std::runtime_error("The official header requires n - r = q.");
        }
    }

    if (instance.n <= 0 || instance.p <= 0 || q <= 0 || q > instance.n ||
        instance.p > instance.n - q) {
        throw std::runtime_error("Require n > 0, p > 0, q > 0 and p + q <= n.");
    }

    instance.is_q.assign(static_cast<std::size_t>(instance.n), 0);
    instance.q_vertices.resize(static_cast<std::size_t>(q));
    for (int i = 0; i < q; ++i) {
        int vertex = r + i;
        if (format == Format::Matrix &&
            (!(input >> vertex) || vertex < 0 || vertex >= instance.n ||
             instance.is_q[static_cast<std::size_t>(vertex)])) {
            throw std::runtime_error("Fixed-Q indices must be distinct and in [0, n).");
        }
        instance.q_vertices[static_cast<std::size_t>(i)] = vertex;
        instance.is_q[static_cast<std::size_t>(vertex)] = 1;
    }

    const auto side = static_cast<std::size_t>(instance.n);
    if (side > std::numeric_limits<std::size_t>::max() / side / sizeof(Instance::Distance)) {
        throw std::runtime_error("The distance matrix is too large.");
    }
    // The matrix and coordinate readers write every cell; an edge list starts from zeros.
    instance.distance_matrix =
        format == Format::EdgeList
            ? std::make_unique<Instance::Distance[]>(side * side)
            : std::make_unique_for_overwrite<Instance::Distance[]>(side * side);

    switch (format) {
        case Format::Matrix: read_matrix(input, instance); break;
        case Format::EdgeList: read_edge_list(input, instance); break;
        case Format::Coordinates: read_coordinates(input, instance, ceil_rounding, threads); break;
    }
    return instance;
}

}  // namespace cpdp
