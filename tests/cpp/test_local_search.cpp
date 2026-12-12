// Local search: coverage never drops, sets never grow, swaps, determinism.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <vector>

#include "core/coverage.hpp"
#include "core/execution.hpp"
#include "core/greedy.hpp"
#include "core/local_search.hpp"
#include "doctest/doctest.h"

using openprimer::CoverageMatrix;
using openprimer::LocalSearchOptions;
using openprimer::LocalSearchResult;
using openprimer::ThreadPool;

namespace {

struct Instance {
    CoverageMatrix coverage;
    std::vector<double> cost;
    std::vector<double> quality; // primers x templates
    std::size_t templates;
};

Instance random_instance(std::size_t primers, std::size_t templates,
                         double density, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> unit(0, 1);
    Instance instance{CoverageMatrix(primers, templates, std::size_t{1} << 28),
                      std::vector<double>(primers, 0.0),
                      std::vector<double>(primers * templates, 0.0), templates};
    for (std::size_t p = 0; p < primers; ++p) {
        instance.cost[p] = 0.1 * static_cast<double>(rng() % 4);
        for (std::size_t t = 0; t < templates; ++t) {
            if (unit(rng) < density) {
                instance.coverage.set(p, t);
                instance.quality[(p * templates) + t] = unit(rng);
            }
        }
    }
    return instance;
}

std::vector<std::size_t> greedy_set(const Instance &instance) {
    ThreadPool pool(1);
    std::vector<double> factor(instance.cost.size());
    for (std::size_t p = 0; p < factor.size(); ++p) {
        factor[p] = std::exp(-instance.cost[p]);
    }
    const auto result = openprimer::greedy_select(
        instance.coverage, factor, {}, {}, openprimer::GreedyOptions{}, pool);
    std::vector<std::size_t> set;
    set.reserve(result.picks.size());
    for (const auto &pick : result.picks) {
        set.push_back(pick.primer);
    }
    return set;
}

LocalSearchResult run(const Instance &instance,
                      const std::vector<std::size_t> &start,
                      const LocalSearchOptions &options, unsigned threads = 1,
                      const std::vector<std::uint8_t> &allowed = {}) {
    ThreadPool pool(threads);
    const openprimer::QualityFn quality = [&](std::size_t p, std::size_t t) {
        return instance.quality[(p * instance.templates) + t];
    };
    return openprimer::local_search(instance.coverage, instance.cost, allowed,
                                    quality, start, options, pool);
}

std::vector<bool> covered_by(const Instance &instance,
                             const std::vector<std::size_t> &set) {
    std::vector<bool> covered(instance.templates, false);
    for (const std::size_t p : set) {
        for (std::size_t t = 0; t < instance.templates; ++t) {
            if (instance.coverage.covers(p, t)) {
                covered[t] = true;
            }
        }
    }
    return covered;
}

} // namespace

TEST_CASE("coverage never drops and the set never grows") {
    for (unsigned seed = 1; seed <= 10; ++seed) {
        const Instance instance = random_instance(120, 100, 0.07, seed);
        const auto start = greedy_set(instance);
        const auto result = run(instance, start, LocalSearchOptions{});
        const auto before = covered_by(instance, start);
        const auto after = covered_by(instance, result.set);
        for (std::size_t t = 0; t < instance.templates; ++t) {
            CHECK((!before[t] || after[t]));
        }
        CHECK(result.set.size() <= start.size());
        CHECK(result.covered == static_cast<std::size_t>(std::count(
                                    after.begin(), after.end(), true)));
    }
}

TEST_CASE("redundant primers are dropped") {
    const Instance instance = random_instance(80, 60, 0.1, 4);
    auto start = greedy_set(instance);
    // add primers that add nothing
    std::vector<std::size_t> padded = start;
    for (std::size_t p = 0; p < 80 && padded.size() < start.size() + 4; ++p) {
        if (std::find(padded.begin(), padded.end(), p) == padded.end()) {
            padded.push_back(p);
        }
    }
    LocalSearchOptions options;
    options.max_iterations = 0;
    const auto result = run(instance, padded, options);
    CHECK(result.dropped >= 1);
    CHECK(result.set.size() + result.dropped == padded.size());
    // every primer left covers a template that no other primer covers
    for (std::size_t k = 0; k < result.set.size(); ++k) {
        std::vector<std::size_t> others = result.set;
        others.erase(others.begin() + static_cast<std::ptrdiff_t>(k));
        CHECK(covered_by(instance, others) != covered_by(instance, result.set));
    }
    const auto before = covered_by(instance, padded);
    const auto after = covered_by(instance, result.set);
    CHECK(before == after);
}

TEST_CASE("the search finds smaller sets than greedy on some instances") {
    std::size_t smaller = 0;
    for (unsigned seed = 1; seed <= 25; ++seed) {
        const Instance instance = random_instance(150, 90, 0.05, seed + 40);
        const auto start = greedy_set(instance);
        LocalSearchOptions options;
        options.max_iterations = 200;
        options.noise = 0.5;
        const auto result = run(instance, start, options);
        CHECK(result.set.size() <= start.size());
        smaller += result.set.size() < start.size() ? 1 : 0;
    }
    CHECK(smaller >= 1);
}

TEST_CASE("a cheaper candidate with the same unique coverage is swapped in") {
    Instance instance{CoverageMatrix(3, 4, 1 << 20),
                      {2.0, 0.5, 1.0},
                      std::vector<double>(12, 0.0),
                      4};
    for (std::size_t t : {0U, 1U, 2U, 3U}) {
        instance.coverage.set(0, t);
        instance.coverage.set(1, t);
    }
    instance.coverage.set(2, 0);
    const auto result = run(instance, {0}, LocalSearchOptions{});
    CHECK(result.set == std::vector<std::size_t>{1});
    CHECK(result.swaps == 1);
    CHECK(result.cost == doctest::Approx(0.5));
}

TEST_CASE("a swap that would lose a template is not made") {
    Instance instance{CoverageMatrix(2, 4, 1 << 20),
                      {2.0, 0.1},
                      std::vector<double>(8, 0.0),
                      4};
    for (std::size_t t : {0U, 1U, 2U, 3U}) {
        instance.coverage.set(0, t);
    }
    instance.coverage.set(1, 0);
    const auto result = run(instance, {0}, LocalSearchOptions{});
    CHECK(result.set == std::vector<std::size_t>{0});
    CHECK(result.swaps == 0);
}

TEST_CASE("a better binder replaces an equal one at the same cost") {
    Instance instance{CoverageMatrix(2, 3, 1 << 20),
                      {1.0, 1.0},
                      {0.2, 0.2, 0.2, 0.9, 0.9, 0.9},
                      3};
    for (std::size_t p : {0U, 1U}) {
        for (std::size_t t : {0U, 1U, 2U}) {
            instance.coverage.set(p, t);
        }
    }
    LocalSearchOptions options;
    CHECK(run(instance, {0}, options).set == std::vector<std::size_t>{0});
    options.beta = 0.1;
    const auto result = run(instance, {0}, options);
    CHECK(result.set == std::vector<std::size_t>{1});
    CHECK(result.quality == doctest::Approx(2.7));
}

TEST_CASE("a fixed seed gives one result for any number of threads") {
    const Instance instance = random_instance(300, 150, 0.04, 9);
    const auto start = greedy_set(instance);
    LocalSearchOptions options;
    options.beta = 0.1;
    options.max_iterations = 60;
    const auto one = run(instance, start, options, 1);
    for (unsigned threads : {2U, 4U}) {
        const auto many = run(instance, start, options, threads);
        CHECK(many.set == one.set);
    }
    CHECK(run(instance, start, options, 1).set == one.set);
}

TEST_CASE("a cancelled search returns a valid set and bad input throws") {
    const Instance instance = random_instance(100, 80, 0.08, 6);
    const auto start = greedy_set(instance);
    ThreadPool pool(1);
    openprimer::CancelToken token;
    token.cancel();
    openprimer::Control control;
    control.cancel = &token;
    const openprimer::QualityFn none;
    const auto result =
        openprimer::local_search(instance.coverage, instance.cost, {}, none,
                                 start, LocalSearchOptions{}, pool, control);
    CHECK(result.interrupted);
    const auto before = covered_by(instance, start);
    const auto after = covered_by(instance, result.set);
    CHECK(before == after);
    std::vector<std::uint8_t> allowed(100, 0);
    CHECK_THROWS_AS(run(instance, start, LocalSearchOptions{}, 1, allowed),
                    std::invalid_argument);
}
