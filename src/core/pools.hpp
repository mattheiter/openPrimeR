#ifndef OPENPRIMER_CORE_POOLS_HPP
#define OPENPRIMER_CORE_POOLS_HPP

// The division of a primer set into pools (ticket P02-04; the rule is that of
// P02-02).
//
// What is placed are blocks, each a set of primers that must be together. A
// pool amplifies a template pattern if it holds both primers of a unit that
// amplifies it. Goals, in this order: few pools, few primers over all pools,
// few dimers below the cutoff within a pool, few template patterns (weighted)
// in several pools, and weak dimers. Blocks are packed greedily from several
// orders, then single blocks are moved and pairs swapped while that lowers the
// costs. The result depends only on the input and the seed.

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "core/execution.hpp"

namespace openprimer {

struct PoolProblem {
    std::size_t primers = 0;
    // the primers of each block, each below `primers`
    std::vector<std::vector<std::uint32_t>> blocks;
    // a unit is one primer (first == second) or a pair; it amplifies patterns
    std::vector<std::uint32_t> first;
    std::vector<std::uint32_t> second;
    std::vector<std::vector<std::uint32_t>> patterns;
    // the number of templates of each pattern
    std::vector<double> weight;
    // the worst dimer of each two primers, primers x primers, symmetric
    std::vector<double> energy;
    double cutoff = -11;
    std::size_t capacity = 20;
    // first try pools that are filled evenly
    bool balance = true;
    std::uint64_t seed = 1;
    std::size_t starts = 20;  // random orders besides the one by size
    std::size_t passes = 20;  // of moves and swaps
    std::size_t improved = 3; // the best packings that are improved
};

// pools, primers over all pools, dimers below the cutoff, weight of the
// patterns in several pools, sum of the worst dimers of the pools
using PoolCost = std::array<double, 5>;

struct PoolResult {
    // the pool of each block, from 0; a pool number below `pools` may be empty
    std::vector<std::uint32_t> at;
    std::size_t pools = 0;
    PoolCost cost{};
    // stopped by the control before the improvement ended: the pools are the
    // best found so far
    bool interrupted = false;
};

// Throws std::invalid_argument for input that does not fit together (a block
// larger than the capacity, indices out of range) and std::runtime_error if
// the blocks cannot be divided.
PoolResult divide_into_pools(const PoolProblem &problem,
                             const Control &control = {});

// the costs of an assignment of blocks to `pools` pools
PoolCost pool_costs(const PoolProblem &problem,
                    const std::vector<std::uint32_t> &at, std::size_t pools);

// whether the costs a are lower than b: the first entry that differs (by more
// than 1e-9) decides
bool pool_cost_less(const PoolCost &a, const PoolCost &b);

} // namespace openprimer

#endif
