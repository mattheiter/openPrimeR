#include "core/execution.hpp"

#include <algorithm>
#include <limits>

namespace openprimer {

namespace {

constexpr std::size_t no_error = std::numeric_limits<std::size_t>::max();

bool expired(const Control &control) {
    return control.deadline && Clock::now() >= *control.deadline;
}

bool cancelled(const Control &control) {
    return control.cancel != nullptr && control.cancel->cancelled();
}

} // namespace

bool StopSignal::requested() const {
    return stop_->load() || cancelled(*control_) || expired(*control_);
}

struct ThreadPool::Job {
    const Body &body;
    const Control &control;
    std::size_t items;
    std::size_t chunk_size;
    std::atomic<std::size_t> next{0};
    std::atomic<std::size_t> done{0};
    std::atomic<bool> stop{false};
    // first item of the earliest chunk that failed
    std::atomic<std::size_t> failed{no_error};
    std::mutex error_mutex{};
    std::exception_ptr error{};
};

ThreadPool::ThreadPool(unsigned threads) {
    const unsigned count = std::max(threads, 1U);
    threads_.reserve(count);
    try {
        for (unsigned worker = 0; worker < count; ++worker) {
            threads_.emplace_back([this, worker] { work(worker); });
        }
    } catch (...) {
        shutdown();
        throw;
    }
}

ThreadPool::~ThreadPool() { shutdown(); }

void ThreadPool::shutdown() noexcept {
    {
        const std::lock_guard<std::mutex> lock(mutex_);
        closing_ = true;
    }
    wake_.notify_all();
    for (auto &thread : threads_) {
        thread.join();
    }
    threads_.clear();
}

void ThreadPool::work(unsigned worker) {
    std::uint64_t seen = 0;
    std::unique_lock<std::mutex> lock(mutex_);
    for (;;) {
        wake_.wait(lock, [&] { return closing_ || generation_ != seen; });
        if (closing_) {
            return;
        }
        seen = generation_;
        Job &job = *job_;
        lock.unlock();
        run(job, worker);
        lock.lock();
        if (--active_ == 0) {
            finished_.notify_all();
        }
    }
}

void ThreadPool::run(Job &job, unsigned worker) {
    const StopSignal signal(job.stop, job.control);
    while (!signal.requested()) {
        const std::size_t begin = job.next.fetch_add(job.chunk_size);
        // Chunks are handed out in order, so every chunk before a failed one
        // is already taken and still runs; later ones are left out.
        if (begin >= job.items || begin > job.failed.load()) {
            return;
        }
        const std::size_t end =
            begin + std::min(job.chunk_size, job.items - begin);
        try {
            job.body(Chunk{begin, end, worker, signal});
            // a body that saw the signal may have left items out
            if (!signal.requested()) {
                job.done.fetch_add(end - begin);
            }
        } catch (...) {
            const std::lock_guard<std::mutex> lock(job.error_mutex);
            if (begin < job.failed.load()) {
                job.failed.store(begin);
                job.error = std::current_exception();
            }
        }
    }
}

void ThreadPool::parallel_for(std::size_t items, std::size_t chunk_size,
                              const Body &body, const Control &control) {
    if (chunk_size == 0) {
        throw std::invalid_argument("chunk size must be positive");
    }
    if (control.poll) {
        control.poll();
    }
    // keeps the counter of handed out items from overflowing
    Job job{body, control, items,
            std::min(chunk_size, std::max<std::size_t>(items, 1))};
    std::exception_ptr caller_error;
    {
        std::unique_lock<std::mutex> lock(mutex_);
        if (job_ != nullptr) {
            throw std::logic_error("the thread pool is already running a loop");
        }
        job_ = &job;
        active_ = size();
        ++generation_;
        wake_.notify_all();
        const auto interval =
            std::max(control.interval, std::chrono::milliseconds(1));
        while (
            !finished_.wait_for(lock, interval, [&] { return active_ == 0; })) {
            lock.unlock();
            if (!caller_error) {
                try {
                    if (control.progress) {
                        control.progress({job.done.load(), items});
                    }
                    if (control.poll) {
                        control.poll();
                    }
                } catch (...) {
                    caller_error = std::current_exception();
                    job.stop.store(true);
                }
            }
            lock.lock();
        }
        job_ = nullptr;
    }
    if (caller_error) {
        std::rethrow_exception(caller_error);
    }
    if (job.error) {
        std::rethrow_exception(job.error);
    }
    if (job.done.load() != items) {
        if (cancelled(control)) {
            throw Cancelled();
        }
        throw TimedOut();
    }
    if (control.progress) {
        control.progress({items, items});
    }
    if (control.poll) {
        control.poll();
    }
}

} // namespace openprimer
