#ifndef OPENPRIMER_CORE_EXECUTION_HPP
#define OPENPRIMER_CORE_EXECUTION_HPP

// Chunked parallel work on the core's own pool of standard threads, with
// cancellation, deadline, progress and errors reported to the caller.
//
// Results do not depend on the number of threads or the chunk size as long as a
// body writes only to the items of its chunk and to the scratch memory of its
// worker. The pool lives as long as one call into the core, so no threads are
// left behind when a host process forks.

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <thread>
#include <vector>

namespace openprimer {

struct Cancelled : std::runtime_error {
    Cancelled() : std::runtime_error("the computation was cancelled") {}
};

struct TimedOut : std::runtime_error {
    TimedOut() : std::runtime_error("the time limit was reached") {}
};

class CancelToken {
public:
    void cancel() noexcept { cancelled_.store(true); }
    [[nodiscard]] bool cancelled() const noexcept { return cancelled_.load(); }

private:
    std::atomic<bool> cancelled_{false};
};

using Clock = std::chrono::steady_clock;

struct Progress {
    std::size_t done = 0;
    std::size_t total = 0;
};

// how a caller supervises a computation; all callbacks run on its own thread
struct Control {
    const CancelToken *cancel = nullptr;
    // one deadline can span several parallel loops
    std::optional<Clock::time_point> deadline;
    // called before, during and after a loop; stops it by throwing
    std::function<void()> poll;
    std::function<void(Progress)> progress;
    // how often the caller looks after a running loop
    std::chrono::milliseconds interval{50};
};

// lets a long chunk end early; the loop then reports why it stopped
class StopSignal {
public:
    StopSignal(const std::atomic<bool> &stop, const Control &control)
        : stop_(&stop), control_(&control) {}
    [[nodiscard]] bool requested() const;

private:
    const std::atomic<bool> *stop_;
    const Control *control_;
};

struct Chunk {
    std::size_t begin;
    std::size_t end;
    unsigned worker; // below ThreadPool::size(), for scratch memory
    const StopSignal &stop;
};

class ThreadPool {
public:
    using Body = std::function<void(const Chunk &)>;

    explicit ThreadPool(unsigned threads);
    ~ThreadPool();
    ThreadPool(const ThreadPool &) = delete;
    ThreadPool &operator=(const ThreadPool &) = delete;
    ThreadPool(ThreadPool &&) = delete;
    ThreadPool &operator=(ThreadPool &&) = delete;

    [[nodiscard]] unsigned size() const noexcept {
        return static_cast<unsigned>(threads_.size());
    }

    // Runs body over [0, items) in chunks of at most chunk_size items.
    //
    // If bodies throw, the exception of the first failing chunk is rethrown,
    // whatever the number of threads. Throws Cancelled or TimedOut if the loop
    // stopped before all items were done, and whatever poll or progress threw.
    // One loop at a time: not to be called from a body.
    void parallel_for(std::size_t items, std::size_t chunk_size,
                      const Body &body, const Control &control = {});

private:
    struct Job;

    void work(unsigned worker);
    static void run(Job &job, unsigned worker);
    void shutdown() noexcept;

    std::vector<std::thread> threads_;
    std::mutex mutex_;
    std::condition_variable wake_;
    std::condition_variable finished_;
    Job *job_ = nullptr;
    std::uint64_t generation_ = 0;
    unsigned active_ = 0;
    bool closing_ = false;
};

} // namespace openprimer

#endif
