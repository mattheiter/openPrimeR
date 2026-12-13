// Greedy selection: exactness of the lazy evaluation, termination, gates.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

#include "core/coverage.hpp"
#include "core/execution.hpp"
#include "core/greedy.hpp"
#include "doctest/doctest.h"

using openprimer::CoverageMatrix;
using openprimer::GreedyOptions;
using openprimer::GreedyResult;
using openprimer::GreedyStop;
using openprimer::ThreadPool;

namespace {

struct Instance {
    CoverageMatrix coverage;
    std::vector<double> factor;
    std::vector<double> quality; // primers x templates
    std::size_t templates;
};

Instance random_instance(std::size_t primers, std::size_t templates,
                         double density, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> unit(0, 1);
    Instance instance{CoverageMatrix(primers, templates, std::size_t{1} << 28),
                      std::vector<double>(primers, 1.0),
                      std::vector<double>(primers * templates, 0.0), templates};
    for (std::size_t p = 0; p < primers; ++p) {
        // a few distinct values, so that ties occur
        instance.factor[p] = 1.0 - (0.25 * static_cast<double>(rng() % 3));
        for (std::size_t t = 0; t < templates; ++t) {
            if (unit(rng) < density) {
                instance.coverage.set(p, t);
                instance.quality[(p * templates) + t] =
                    static_cast<double>(rng() % 5) / 4;
            }
        }
    }
    return instance;
}

GreedyResult run(const Instance &instance, const GreedyOptions &options,
                 unsigned threads = 1, std::vector<std::uint8_t> allowed = {}) {
    ThreadPool pool(threads);
    const openprimer::QualityFn quality = [&](std::size_t p, std::size_t t) {
        return instance.quality[(p * instance.templates) + t];
    };
    return openprimer::greedy_select(instance.coverage, instance.factor,
                                     allowed, quality, options, pool);
}

std::vector<std::size_t> picked(const GreedyResult &result) {
    std::vector<std::size_t> out;
    out.reserve(result.picks.size());
    for (const auto &pick : result.picks) {
        out.push_back(pick.primer);
    }
    return out;
}

} // namespace

TEST_CASE("lazy greedy picks what exhaustive greedy picks") {
    for (unsigned seed = 1; seed <= 12; ++seed) {
        const Instance instance = random_instance(150, 130, 0.08, seed);
        for (double beta : {0.0, 0.1, 0.5}) {
            GreedyOptions options;
            options.beta = beta;
            const GreedyResult lazy = run(instance, options);
            options.exhaustive = true;
            const GreedyResult all = run(instance, options);
            CHECK(picked(lazy) == picked(all));
            CHECK(lazy.covered == all.covered);
        }
    }
}

TEST_CASE("with templates covered already, lazy and exhaustive greedy agree") {
    for (unsigned seed = 1; seed <= 12; ++seed) {
        const Instance instance = random_instance(150, 130, 0.08, seed);
        std::mt19937 rng(seed); // NOLINT(bugprone-random-generator-seed)
        // most templates are covered, as in a step of the local search
        std::vector<std::uint64_t> already(instance.coverage.words_per_row(),
                                           0);
        for (std::size_t t = 0; t < instance.templates; ++t) {
            if (rng() % 10 != 0) {
                already[t / 64] |= std::uint64_t{1} << (t % 64);
            }
        }
        for (double beta : {0.0, 0.5}) {
            GreedyOptions options;
            options.beta = beta;
            options.already = already;
            const GreedyResult lazy = run(instance, options);
            options.exhaustive = true;
            const GreedyResult all = run(instance, options);
            CHECK(picked(lazy) == picked(all));
            CHECK(lazy.covered == all.covered);
            CHECK(lazy.coverable == all.coverable);
        }
    }
}

TEST_CASE("lazy evaluation computes far fewer gains with a quality weight") {
    const Instance instance = random_instance(400, 300, 0.05, 7);
    GreedyOptions options;
    options.beta = 0.1;
    const GreedyResult lazy = run(instance, options);
    options.exhaustive = true;
    const GreedyResult all = run(instance, options);
    CHECK(picked(lazy) == picked(all));
    CHECK(lazy.evaluations * 3 < all.evaluations);
}

TEST_CASE("every pick adds coverage and the selection ends") {
    const Instance instance = random_instance(200, 150, 0.04, 3);
    const GreedyResult result = run(instance, GreedyOptions{});
    CHECK(result.picks.size() <= 150);
    std::size_t before = 0;
    for (const auto &pick : result.picks) {
        CHECK(pick.new_templates > 0);
        CHECK(pick.covered == before + pick.new_templates);
        before = pick.covered;
    }
    // what no candidate covers stays uncovered and is reported
    const auto done = static_cast<std::size_t>(
        std::count(result.covered.begin(), result.covered.end(), true));
    CHECK(done == before);
    CHECK(done == result.coverable);
    CHECK(result.stop == GreedyStop::complete);
}

TEST_CASE("a rejected candidate is never selected") {
    const Instance instance = random_instance(120, 100, 0.1, 5);
    std::vector<std::uint8_t> allowed(120, 1);
    for (std::size_t p = 0; p < 120; p += 3) {
        allowed[p] = 0;
    }
    const GreedyResult result = run(instance, GreedyOptions{}, 1, allowed);
    for (const auto &pick : result.picks) {
        CHECK(allowed[pick.primer] == 1);
    }
    // the allowed candidates cover no more than the others would add
    const GreedyResult open = run(instance, GreedyOptions{});
    CHECK(result.coverable <= open.coverable);
}

TEST_CASE("the target stops the selection and the limit is reported") {
    const Instance instance = random_instance(200, 200, 0.05, 11);
    GreedyOptions target;
    target.required = 0.5;
    const GreedyResult half = run(instance, target);
    CHECK(half.stop == GreedyStop::target);
    CHECK(half.picks.back().covered >= 100);
    CHECK(half.picks.size() == 1 + [&] {
        std::size_t n = 0;
        for (const auto &pick : half.picks) {
            n += pick.covered < 100 ? 1 : 0;
        }
        return n;
    }());
    GreedyOptions limit;
    limit.max_primers = 2;
    const GreedyResult two = run(instance, limit);
    CHECK(two.picks.size() == 2);
    CHECK(two.stop == GreedyStop::max_primers);
}

TEST_CASE("results do not depend on the number of threads") {
    const Instance instance = random_instance(500, 260, 0.05, 21);
    GreedyOptions options;
    options.beta = 0.2;
    const GreedyResult one = run(instance, options, 1);
    for (unsigned threads : {2U, 4U}) {
        const GreedyResult many = run(instance, options, threads);
        CHECK(picked(many) == picked(one));
    }
}

TEST_CASE("a candidate with the weight 0 is not used and ties go to the lower "
          "index") {
    Instance instance{CoverageMatrix(3, 4, 1 << 20),
                      {1, 1, 0},
                      std::vector<double>(12, 0.0),
                      4};
    for (std::size_t t : {0U, 1U}) {
        instance.coverage.set(0, t);
        instance.coverage.set(1, t);
    }
    instance.coverage.set(2, 2);
    instance.coverage.set(2, 3);
    const GreedyResult result = run(instance, GreedyOptions{});
    CHECK(picked(result) == std::vector<std::size_t>{0});
    CHECK(result.coverable == 2);
}

TEST_CASE("a better binder wins between equal coverage, and bad input throws") {
    Instance instance{
        CoverageMatrix(2, 3, 1 << 20), {1, 1}, std::vector<double>(6, 0.0), 3};
    for (std::size_t p : {0U, 1U}) {
        for (std::size_t t : {0U, 1U, 2U}) {
            instance.coverage.set(p, t);
        }
    }
    instance.quality = {0.2, 0.2, 0.2, 0.9, 0.9, 0.9};
    GreedyOptions options;
    CHECK(picked(run(instance, options)) == std::vector<std::size_t>{0});
    options.beta = 0.1;
    CHECK(picked(run(instance, options)) == std::vector<std::size_t>{1});
    options.required = 2;
    CHECK_THROWS_AS(run(instance, options), std::invalid_argument);
}

TEST_CASE("a share that is not exact as a double still stops at its count") {
    // 0.55 * 100 is 55.00000000000001: 55 templates meet the target
    Instance instance{CoverageMatrix(100, 100, std::size_t{1} << 28),
                      std::vector<double>(100, 1.0),
                      std::vector<double>(100UL * 100UL, 1.0), 100};
    for (std::size_t p = 0; p < 100; ++p) {
        instance.coverage.set(p, p);
    }
    for (const double share : {0.55, 0.07, 0.14, 0.28, 0.56}) {
        GreedyOptions options;
        options.required = share;
        const GreedyResult result = run(instance, options);
        CAPTURE(share);
        CHECK(result.stop == GreedyStop::target);
        CHECK(result.picks.size() ==
              static_cast<std::size_t>(std::llround(share * 100)));
    }
}

TEST_CASE("rows decided on demand give the picks of the exact rows") {
    std::size_t undecided = 0;
    for (unsigned seed = 1; seed <= 12; ++seed) {
        const Instance exact = random_instance(150, 130, 0.05, seed);
        // upper bounds: the exact pairs and as many again that are rejected
        const Instance extra = random_instance(150, 130, 0.05, seed + 100);
        for (double beta : {0.0, 0.5}) {
            for (const std::size_t limit : {std::size_t{0}, std::size_t{4}}) {
                for (const double required : {1.0, 0.6}) {
                    CoverageMatrix rows = exact.coverage;
                    for (std::size_t p = 0; p < rows.primers(); ++p) {
                        for (std::size_t t = 0; t < rows.templates(); ++t) {
                            if (extra.coverage.covers(p, t)) {
                                rows.set(p, t);
                            }
                        }
                    }
                    GreedyOptions options;
                    options.beta = beta;
                    options.max_primers = limit;
                    options.required = required;
                    const GreedyResult all = run(exact, options);
                    options.decide =
                        [&](std::span<const std::size_t> primers,
                            std::span<const std::uint64_t> wanted) {
                            for (const std::size_t p : primers) {
                                for (std::size_t t = 0; t < rows.templates();
                                     ++t) {
                                    if ((wanted.empty() ||
                                         ((wanted[t / 64] >> (t % 64)) & 1U) !=
                                             0) &&
                                        !exact.coverage.covers(p, t)) {
                                        rows.reset(p, t);
                                    }
                                }
                            }
                        };
                    ThreadPool pool(2);
                    const openprimer::QualityFn quality = [&](std::size_t p,
                                                              std::size_t t) {
                        return exact.quality[(p * exact.templates) + t];
                    };
                    const GreedyResult demand = openprimer::greedy_select(
                        rows, exact.factor, {}, quality, options, pool);
                    CHECK(picked(demand) == picked(all));
                    CHECK(demand.covered == all.covered);
                    CHECK(demand.coverable == all.coverable);
                    CHECK(demand.stop == all.stop);
                    for (std::size_t p = 0; p < rows.primers(); ++p) {
                        undecided += rows.count(p) - exact.coverage.count(p);
                    }
                }
            }
        }
    }
    // not everything was asked for
    CHECK(undecided > 0);
}

TEST_CASE("a time limit while rows are decided keeps the picks so far") {
    const Instance instance = random_instance(150, 130, 0.05, 3);
    GreedyOptions options;
    const std::vector<std::size_t> all = picked(run(instance, options));
    REQUIRE(all.size() > 3);
    for (const std::size_t calls : {0U, 1U, 5U}) {
        std::size_t left = calls;
        options.decide = [&](std::span<const std::size_t>,
                             std::span<const std::uint64_t>) {
            if (left == 0) {
                throw openprimer::TimedOut();
            }
            --left;
        };
        const GreedyResult result = run(instance, options);
        CHECK(result.stop == GreedyStop::interrupted);
        const std::vector<std::size_t> some = picked(result);
        REQUIRE(some.size() < all.size());
        CHECK(std::equal(some.begin(), some.end(), all.begin()));
    }
}
