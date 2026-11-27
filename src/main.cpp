#include "instance.h"
#include "solver.h"

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cstdint>
#include <exception>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

struct Options {
    std::string instance_path;
    cpdp::SolverConfig solver;
    bool result_only = false;
    bool help = false;
};

void print_usage(const char* program) {
    std::cout
        << "Usage: " << program << " INSTANCE [options]\n\n"
        << "Conditional p-dispersion problem: GRASP and GVNS with an exact threshold-clique\n"
        << "test and Target-Threshold Clique Search (TTCS) after stagnation.\n\n"
        << "  --seed N           random seed (default 42)\n"
        << "  --threads N        worker threads (default 8; results do not depend on it)\n"
        << "  --iterations N     main-loop iteration limit (default 500)\n"
        << "  --time-limit-ms N  soft time limit, 0 = none (default 0)\n"
        << "  --result-only      print only the objective and the vertex sets\n\n"
        << "Ablations (the defaults are the published configuration):\n"
        << "  --no-ttcs          disable TTCS: stop at the first stagnation\n"
        << "  --ttcs-starts K    TTCS starts: incumbent + K-1 perturbed copies (default 15)\n"
        << "  --plateau-reset 0|1  an equal objective with a better profile also updates\n"
        << "                     the incumbent and resets the stagnation counter (default 1)\n"
        << "  --help             show this help\n";
}

template <class Integer>
Integer parse_integer(std::string_view text, std::string_view option) {
    Integer value{};
    const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), value);
    if (error != std::errc{} || end != text.data() + text.size()) {
        throw std::invalid_argument("Invalid integer for " + std::string(option));
    }
    return value;
}

Options parse_options(int argc, char** argv) {
    Options options;
    for (int i = 1; i < argc; ++i) {
        const std::string_view arg = argv[i];
        const auto value = [&]() -> std::string_view {
            if (++i == argc) {
                throw std::invalid_argument("Missing value for " + std::string(arg));
            }
            return argv[i];
        };
        if (arg == "--help" || arg == "-h") {
            options.help = true;
        } else if (arg == "--seed") {
            options.solver.seed = parse_integer<std::uint64_t>(value(), arg);
        } else if (arg == "--threads") {
            options.solver.threads = parse_integer<int>(value(), arg);
        } else if (arg == "--iterations") {
            options.solver.iterations = parse_integer<int>(value(), arg);
        } else if (arg == "--time-limit-ms") {
            options.solver.time_limit_ms = parse_integer<long long>(value(), arg);
        } else if (arg == "--no-ttcs") {
            options.solver.use_ttcs = false;
        } else if (arg == "--ttcs-starts") {
            options.solver.ttcs_starts = parse_integer<int>(value(), arg);
        } else if (arg == "--plateau-reset") {
            const int flag = parse_integer<int>(value(), arg);
            if (flag != 0 && flag != 1) {
                throw std::invalid_argument("--plateau-reset expects 0 or 1");
            }
            options.solver.plateau_reset = flag == 1;
        } else if (arg == "--result-only") {
            options.result_only = true;
        } else if (arg.starts_with('-')) {
            throw std::invalid_argument("Unknown option: " + std::string(arg));
        } else if (options.instance_path.empty()) {
            options.instance_path = arg;
        } else {
            throw std::invalid_argument("Only one instance path is accepted.");
        }
    }
    if (!options.help && options.instance_path.empty()) {
        throw std::invalid_argument("An instance path is required (see --help).");
    }
    return options;
}

void print_vertices(std::ostream& out, std::string_view name, std::vector<int> vertices) {
    std::sort(vertices.begin(), vertices.end());
    out << name;
    for (int v : vertices) {
        out << ' ' << v;
    }
    out << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const Options options = parse_options(argc, argv);
        if (options.help) {
            print_usage(argv[0]);
            return 0;
        }

        const auto load_start = std::chrono::steady_clock::now();
        const cpdp::Instance instance =
            cpdp::read_instance(options.instance_path, options.solver.threads);
        const double load_ms = std::chrono::duration<double, std::milli>(
                                   std::chrono::steady_clock::now() - load_start)
                                   .count();
        const cpdp::SolveResult result = cpdp::solve(instance, options.solver);

        std::ostream& out = std::cout;
        out << std::fixed << std::setprecision(6);
        out << "best_value " << result.best.value << '\n';
        print_vertices(out, "P", result.best.selected);
        print_vertices(out, "Q", instance.q_vertices);
        if (options.result_only) {
            return 0;
        }
        const cpdp::SolveStats& s = result.stats;
        const cpdp::SolverConfig& c = options.solver;
        out << "n " << instance.n << '\n'
            << "p " << instance.p << '\n'
            << "q " << instance.q_vertices.size() << '\n'
            << "seed " << c.seed << '\n'
            << "threads " << c.threads << '\n'
            << "iterations " << c.iterations << '\n'
            << "time_limit_ms " << c.time_limit_ms << '\n'
            << "ttcs " << (c.use_ttcs ? 1 : 0) << '\n'
            << "ttcs_starts " << c.ttcs_starts << '\n'
            << "plateau_reset " << (c.plateau_reset ? 1 : 0) << '\n'
            << "stagnation_limit " << s.stagnation_limit << '\n'
            << "stop_reason " << cpdp::to_string(s.stop_reason) << '\n'
            << "exact_certificate "
            << (s.stop_reason == cpdp::StopReason::ExactCertificate ? 1 : 0) << '\n'
            << "dynamic_iterations_completed " << s.iterations << '\n'
            << "initial_active_candidates " << s.initial_active_candidates << '\n'
            << "final_active_candidates " << s.final_active_candidates << '\n'
            << "exact_ladder_steps " << s.exact_ladder_steps << '\n'
            << "exact_commits " << s.exact_commits << '\n'
            << "plateau_accepts " << s.plateau_accepts << '\n'
            << "ttcs_calls " << s.ttcs_calls << '\n'
            << "ttcs_successes " << s.ttcs_successes << '\n'
            << "ttcs_total_gain " << s.ttcs_total_gain << '\n'
            << "ttcs_work " << s.ttcs_work << '\n'
            << "time_ttcs_ms " << s.time_ttcs_ms << '\n'
            << "time_load_ms " << load_ms << '\n'
            << "time_solver_ms " << s.time_solver_ms << '\n'
            << "time_total_ms " << load_ms + s.time_solver_ms << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}
