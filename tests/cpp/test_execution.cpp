#include "core/execution.hpp"
#include "doctest/doctest.h"

#include <atomic>
#include <chrono>
#include <numeric>
#include <string>
#include <thread>
#include <vector>

using openprimer::Cancelled;
using openprimer::CancelToken;
using openprimer::Chunk;
using openprimer::Clock;
using openprimer::Control;
using openprimer::Progress;
using openprimer::ThreadPool;
using openprimer::TimedOut;
using std::chrono::milliseconds;

namespace {

const unsigned thread_counts[] = {1, 2, 3, 8};

// one millisecond per item: 100 seconds of work for 100,000 items
void sleep_items(const Chunk &chunk) {
    for (std::size_t i = chunk.begin; i < chunk.end; ++i) {
        if (chunk.stop.requested()) {
            return;
        }
        std::this_thread::sleep_for(milliseconds(1));
    }
}

double seconds_since(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

} // namespace

TEST_CASE("every item is done once, whatever threads and chunks") {
    constexpr std::size_t items = 5000;
    std::vector<std::size_t> expected(items);
    for (std::size_t i = 0; i < items; ++i) {
        expected[i] = i * i + 1;
    }
    for (const unsigned threads : thread_counts) {
        ThreadPool pool(threads);
        CHECK(pool.size() == threads);
        for (const std::size_t chunk : {1U, 7U, 1000U, 100000U}) {
            CAPTURE(threads);
            CAPTURE(chunk);
            std::vector<std::size_t> result(items, 0);
            // scratch memory of a worker is used by one thread at a time
            std::vector<std::size_t> scratch(pool.size(), 0);
            pool.parallel_for(items, chunk, [&](const Chunk &part) {
                for (std::size_t i = part.begin; i < part.end; ++i) {
                    result[i] += i * i + 1;
                    ++scratch.at(part.worker);
                }
            });
            CHECK(result == expected);
            CHECK(std::accumulate(scratch.begin(), scratch.end(),
                                  std::size_t{0}) == items);
        }
    }
}

TEST_CASE("loops without items and invalid chunks") {
    ThreadPool pool(0);
    CHECK(pool.size() == 1);
    bool called = false;
    pool.parallel_for(0, 4, [&](const Chunk &) { called = true; });
    CHECK_FALSE(called);
    CHECK_THROWS_AS(pool.parallel_for(1, 0, [](const Chunk &) {}),
                    std::invalid_argument);
}

TEST_CASE("the error of the first failing chunk reaches the caller") {
    for (const unsigned threads : thread_counts) {
        ThreadPool pool(threads);
        for (int repeat = 0; repeat < 50; ++repeat) {
            CHECK_THROWS_WITH_AS(
                pool.parallel_for(
                    1000, 3,
                    [](const Chunk &part) {
                        for (std::size_t i = part.begin; i < part.end; ++i) {
                            if (i % 300 == 100) {
                                throw std::runtime_error(std::to_string(i));
                            }
                        }
                    }),
                "100", std::runtime_error);
        }
        std::atomic<int> count{0}; // the pool is still usable
        pool.parallel_for(100, 1, [&](const Chunk &) { ++count; });
        CHECK(count == 100);
    }
}

TEST_CASE("a cancelled loop stops soon") {
    for (const std::size_t chunk : {1U, 100000U}) {
        ThreadPool pool(4);
        CancelToken token;
        Control control;
        control.cancel = &token;
        const auto start = Clock::now();
        std::thread other([&] {
            std::this_thread::sleep_for(milliseconds(50));
            token.cancel();
        });
        CHECK_THROWS_AS(pool.parallel_for(100000, chunk, sleep_items, control),
                        Cancelled);
        other.join();
        CHECK(seconds_since(start) < 5);
    }
}

TEST_CASE("a loop stops at its deadline") {
    ThreadPool pool(4);
    Control control;
    const auto start = Clock::now();
    control.deadline = start + milliseconds(100);
    CHECK_THROWS_AS(pool.parallel_for(100000, 10, sleep_items, control),
                    TimedOut);
    CHECK(seconds_since(start) >= 0.1);
    CHECK(seconds_since(start) < 5);
    // the deadline holds for later loops, which then do nothing
    std::atomic<int> count{0};
    CHECK_THROWS_AS(pool.parallel_for(
                        10, 1, [&](const Chunk &) { ++count; }, control),
                    TimedOut);
    CHECK(count == 0);
}

TEST_CASE("the caller can stop a loop by throwing from poll") {
    struct Interrupted {};
    ThreadPool pool(2);
    Control control;
    control.interval = milliseconds(5);
    int polls = 0;
    control.poll = [&] {
        if (++polls == 4) {
            // like R, which interrupts with a type of its own
            throw Interrupted{}; // NOLINT(bugprone-std-exception-baseclass)
        }
    };
    const auto start = Clock::now();
    CHECK_THROWS_AS(pool.parallel_for(100000, 1, sleep_items, control),
                    Interrupted);
    CHECK(seconds_since(start) < 5);
}

TEST_CASE("short loops are polled and report their end") {
    ThreadPool pool(2);
    Control control;
    int polls = 0;
    std::vector<Progress> reports;
    control.poll = [&] { ++polls; };
    control.progress = [&](Progress progress) { reports.push_back(progress); };
    control.interval = milliseconds(2);
    pool.parallel_for(60, 1, sleep_items, control);
    CHECK(polls >= 2);
    REQUIRE_FALSE(reports.empty());
    CHECK(reports.back().done == 60);
    CHECK(reports.back().total == 60);
    for (std::size_t i = 1; i < reports.size(); ++i) {
        CHECK(reports[i - 1].done <= reports[i].done);
    }
}
