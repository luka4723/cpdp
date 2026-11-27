#include "parallel.h"

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <exception>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>

namespace cpdp {

// Persistent workers. Teams of more than four threads use the calling thread
// as worker 0 and let idle workers spin briefly before sleeping, which keeps
// the many short kernels of the local search cheap to dispatch.
class ThreadTeam {
public:
    explicit ThreadTeam(int threads) : threads_(std::max(1, threads)) {
        const int first_worker = caller_participates() ? 1 : 0;
        try {
            for (int id = first_worker; id < threads_; ++id) {
                workers_.emplace_back([this, id] { worker_loop(id); });
            }
        } catch (...) {
            stop_workers();
            throw;
        }
    }

    ~ThreadTeam() { stop_workers(); }

    ThreadTeam(const ThreadTeam&) = delete;
    ThreadTeam& operator=(const ThreadTeam&) = delete;

    [[nodiscard]] int size() const noexcept { return threads_; }

    void run(std::size_t count, const RangeFunction& function) {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            count_ = count;
            job_ = &function;
            error_ = nullptr;
            remaining_.store(threads_, std::memory_order_release);
            generation_.fetch_add(1, std::memory_order_acq_rel);
        }
        start_.notify_all();

        if (caller_participates()) {
            run_range(0);
            finish_range();
            for (int spin = 0; spin < 64 && remaining_.load(std::memory_order_acquire) != 0;
                 ++spin) {
                std::this_thread::yield();
            }
        }

        std::unique_lock<std::mutex> lock(mutex_);
        done_.wait(lock, [this] { return remaining_.load(std::memory_order_acquire) == 0; });
        const std::exception_ptr error = error_;
        job_ = nullptr;
        lock.unlock();
        if (error) {
            std::rethrow_exception(error);
        }
    }

private:
    [[nodiscard]] bool caller_participates() const noexcept { return threads_ > 4; }

    void run_range(int id) {
        try {
            const auto worker = static_cast<std::size_t>(id);
            const auto team = static_cast<std::size_t>(threads_);
            (*job_)(count_ * worker / team, count_ * (worker + 1) / team, worker);
        } catch (...) {
            std::lock_guard<std::mutex> lock(mutex_);
            if (!error_) {
                error_ = std::current_exception();
            }
        }
    }

    void finish_range() {
        if (remaining_.fetch_sub(1, std::memory_order_acq_rel) == 1) {
            std::lock_guard<std::mutex> lock(mutex_);
            done_.notify_one();
        }
    }

    void worker_loop(int id) {
        std::uint64_t seen = 0;
        while (true) {
            if (caller_participates()) {
                for (int spin = 0;
                     spin < 64 && generation_.load(std::memory_order_acquire) == seen; ++spin) {
                    std::this_thread::yield();
                }
            }
            std::uint64_t generation = generation_.load(std::memory_order_acquire);
            if (generation == seen) {
                std::unique_lock<std::mutex> lock(mutex_);
                start_.wait(lock, [this, seen] {
                    return generation_.load(std::memory_order_acquire) != seen;
                });
                generation = generation_.load(std::memory_order_acquire);
            }
            if (stopping_.load(std::memory_order_acquire)) {
                return;
            }
            seen = generation;
            run_range(id);
            finish_range();
        }
    }

    void stop_workers() noexcept {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            stopping_.store(true, std::memory_order_release);
            generation_.fetch_add(1, std::memory_order_acq_rel);
        }
        start_.notify_all();
        for (std::thread& worker : workers_) {
            if (worker.joinable()) {
                worker.join();
            }
        }
    }

    int threads_ = 1;
    std::vector<std::thread> workers_;
    std::mutex mutex_;
    std::condition_variable start_;
    std::condition_variable done_;
    std::atomic<bool> stopping_{false};
    std::atomic<std::uint64_t> generation_{0};
    std::atomic<int> remaining_{0};
    std::size_t count_ = 0;
    const RangeFunction* job_ = nullptr;
    std::exception_ptr error_;
};

namespace {
thread_local ThreadTeam* current_team = nullptr;
}  // namespace

int team_size() { return current_team == nullptr ? 1 : current_team->size(); }

void run_on_team(std::size_t count, const RangeFunction& f) {
    if (current_team == nullptr) {
        throw std::logic_error("run_on_team() requires an active thread team.");
    }
    current_team->run(count, f);
}

TeamScope::TeamScope(int threads) {
    if (current_team != nullptr) {
        throw std::logic_error("Nested solver execution is not supported.");
    }
    if (threads > 1) {
        team_ = std::make_unique<ThreadTeam>(threads);
        current_team = team_.get();
    }
}

TeamScope::~TeamScope() { current_team = nullptr; }

}  // namespace cpdp
