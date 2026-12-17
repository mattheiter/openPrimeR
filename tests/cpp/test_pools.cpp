// Division into pools: limits, units that stay whole, dimers apart, the costs
// kept by the search, determinism and the stop at a deadline.

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <random>
#include <set>
#include <stdexcept>
#include <vector>

#include "core/execution.hpp"
#include "core/pools.hpp"
#include "doctest/doctest.h"

using openprimer::PoolProblem;
using openprimer::PoolResult;

namespace {

// primers 0..n-1; unit u is the pair (u, n / 2 + u) and amplifies some patterns
PoolProblem pairs(std::size_t n, std::size_t patterns, std::size_t capacity,
                  unsigned seed, double dimers = 0.2) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> unit(0, 1);
    PoolProblem problem;
    problem.primers = n;
    problem.capacity = capacity;
    problem.weight.assign(patterns, 1.0);
    problem.energy.assign(n * n, 0.0);
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = a + 1; b < n; ++b) {
            const double e = unit(rng) < dimers ? -14.0 : -5.0 * unit(rng);
            problem.energy[a * n + b] = e;
            problem.energy[b * n + a] = e;
        }
    }
    for (std::size_t u = 0; u < n / 2; ++u) {
        problem.first.push_back(static_cast<std::uint32_t>(u));
        problem.second.push_back(static_cast<std::uint32_t>(n / 2 + u));
        std::vector<std::uint32_t> amplified;
        for (std::size_t p = 0; p < patterns; ++p) {
            if (unit(rng) < 0.25) {
                amplified.push_back(static_cast<std::uint32_t>(p));
            }
        }
        problem.patterns.push_back(amplified);
        problem.blocks.push_back({static_cast<std::uint32_t>(u),
                                  static_cast<std::uint32_t>(n / 2 + u)});
    }
    return problem;
}

std::vector<std::set<std::uint32_t>> pools_of(const PoolProblem &problem,
                                              const PoolResult &result) {
    std::vector<std::set<std::uint32_t>> pools(result.pools);
    for (std::size_t b = 0; b < problem.blocks.size(); ++b) {
        pools[result.at[b]].insert(problem.blocks[b].begin(),
                                   problem.blocks[b].end());
    }
    return pools;
}

} // namespace

TEST_CASE("pools: single primers are divided evenly and within the limit") {
    PoolProblem problem;
    problem.primers = 6;
    problem.capacity = 3;
    problem.weight = {1, 1, 1};
    problem.energy.assign(36, 0.0);
    for (std::uint32_t p = 0; p < 6; ++p) {
        problem.first.push_back(p);
        problem.second.push_back(p);
        problem.patterns.push_back({p % 3});
        problem.blocks.push_back({p});
    }
    const PoolResult result = openprimer::divide_into_pools(problem);
    const auto pools = pools_of(problem, result);
    CHECK(result.pools == 2);
    CHECK(pools[0].size() == 3);
    CHECK(pools[1].size() == 3);
    CHECK_FALSE(result.interrupted);
    // two primers per pattern: the patterns are in both pools or in one each,
    // and the costs say which
    CHECK(result.cost[0] == 2);
    CHECK(result.cost[1] == 6);
}

TEST_CASE("pools: primers with a strong dimer are put apart") {
    PoolProblem problem;
    problem.primers = 6;
    problem.capacity = 3;
    problem.weight = {1};
    problem.energy.assign(36, 0.0);
    for (const auto [a, b] : {std::pair{0, 1}, {2, 3}, {4, 5}}) {
        problem.energy[static_cast<std::size_t>(a) * 6 + b] = -14;
        problem.energy[static_cast<std::size_t>(b) * 6 + a] = -14;
    }
    for (std::uint32_t p = 0; p < 6; ++p) {
        problem.first.push_back(p);
        problem.second.push_back(p);
        problem.patterns.push_back({0});
        problem.blocks.push_back({p});
    }
    const PoolResult result = openprimer::divide_into_pools(problem);
    CHECK(result.pools == 2);
    CHECK(result.cost[2] == 0);
    CHECK(result.cost[4] == doctest::Approx(0.0));
}

TEST_CASE("pools: pairs stay together, pools stay within the limit, and the "
          "costs are those of a full recomputation") {
    for (const unsigned seed : {1U, 2U, 3U, 4U}) {
        const PoolProblem problem = pairs(40, 60, 12, seed);
        const PoolResult result = openprimer::divide_into_pools(problem);
        const auto pools = pools_of(problem, result);
        CHECK(result.pools >= 4); // 40 primers, 12 in a pool
        for (const auto &pool : pools) {
            CHECK(pool.size() <= 12);
        }
        for (std::size_t u = 0; u < problem.first.size(); ++u) {
            const auto &pool = pools[result.at[u]];
            CHECK(pool.contains(problem.first[u]));
            CHECK(pool.contains(problem.second[u]));
        }
        const auto again =
            openprimer::pool_costs(problem, result.at, result.pools);
        for (std::size_t i = 0; i < again.size(); ++i) {
            CHECK(result.cost[i] == doctest::Approx(again[i]));
        }
        // a single pool of everything cannot be cheaper in pools than this
        const auto one = openprimer::pool_costs(
            problem, std::vector<std::uint32_t>(problem.blocks.size(), 0), 1);
        CHECK(one[0] == 1);
        CHECK(result.cost[0] >= 1);
    }
}

TEST_CASE("pools: the search lowers the costs of the packing") {
    PoolProblem problem = pairs(40, 60, 12, 5);
    problem.passes = 0;
    const PoolResult packed = openprimer::divide_into_pools(problem);
    problem.passes = 20;
    const PoolResult improved = openprimer::divide_into_pools(problem);
    CHECK_FALSE(openprimer::pool_cost_less(packed.cost, improved.cost));
}

TEST_CASE("pools: the result depends only on the input") {
    const PoolProblem problem = pairs(40, 60, 12, 7);
    const PoolResult a = openprimer::divide_into_pools(problem);
    const PoolResult b = openprimer::divide_into_pools(problem);
    CHECK(a.at == b.at);
    CHECK(a.cost == b.cost);
}

TEST_CASE(
    "pools: a deadline in the past gives valid pools, marked as stopped") {
    const PoolProblem problem = pairs(60, 80, 12, 8);
    openprimer::Control control;
    control.deadline = openprimer::Clock::now() - std::chrono::seconds(1);
    const PoolResult result = openprimer::divide_into_pools(problem, control);
    CHECK(result.interrupted);
    const auto pools = pools_of(problem, result);
    for (const auto &pool : pools) {
        CHECK(pool.size() <= 12);
    }
    for (std::size_t u = 0; u < problem.first.size(); ++u) {
        CHECK(pools[result.at[u]].contains(problem.first[u]));
        CHECK(pools[result.at[u]].contains(problem.second[u]));
    }
}

TEST_CASE("pools: input that does not fit is refused") {
    PoolProblem problem = pairs(10, 5, 1, 9); // pairs cannot fit a pool of 1
    CHECK_THROWS_AS(openprimer::divide_into_pools(problem),
                    std::invalid_argument);
    problem = pairs(10, 5, 4, 9);
    problem.blocks[0].push_back(99);
    CHECK_THROWS_AS(openprimer::divide_into_pools(problem),
                    std::invalid_argument);
    problem = pairs(10, 5, 4, 9);
    problem.energy.pop_back();
    CHECK_THROWS_AS(openprimer::divide_into_pools(problem),
                    std::invalid_argument);
    problem = pairs(10, 5, 4, 9);
    CHECK(openprimer::divide_into_pools(problem).pools >= 3);
    problem.blocks.clear();
    CHECK(openprimer::divide_into_pools(problem).pools == 0);
}
