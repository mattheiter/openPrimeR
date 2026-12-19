// R bindings of the division into pools (ticket P02-04, core/pools.hpp).

#include <Rcpp.h>

#include <cstdint>
#include <stdexcept>
#include <vector>

#include "bind_common.h"
#include "core/pools.hpp"

namespace {

std::uint32_t index(int value, std::size_t limit, const char *what) {
    if (value == NA_INTEGER || value < 1 ||
        static_cast<std::size_t>(value) > limit) {
        Rcpp::stop("%s must be between 1 and %d", what,
                   static_cast<int>(limit));
    }
    return static_cast<std::uint32_t>(value - 1);
}

openprimer::PoolProblem
problem(const Rcpp::List &blocks, const Rcpp::IntegerVector &first,
        const Rcpp::IntegerVector &second, const Rcpp::LogicalMatrix &cover,
        const Rcpp::NumericVector &weight, const Rcpp::NumericMatrix &energy,
        double cutoff, int capacity, bool balance, int seed) {
    openprimer::PoolProblem result;
    result.primers = static_cast<std::size_t>(energy.nrow());
    if (energy.ncol() != energy.nrow()) {
        Rcpp::stop("the dimers must be a square matrix");
    }
    if (first.size() != second.size() || first.size() != cover.nrow() ||
        static_cast<std::size_t>(cover.ncol()) !=
            static_cast<std::size_t>(weight.size())) {
        Rcpp::stop("the units, patterns and weights do not fit together");
    }
    if (capacity < 1) {
        Rcpp::stop("the capacity of a pool must be at least 1");
    }
    for (R_xlen_t i = 0; i < blocks.size(); ++i) {
        const Rcpp::IntegerVector block = blocks[i];
        std::vector<std::uint32_t> primers;
        for (const int primer : block) {
            primers.push_back(index(primer, result.primers, "a primer"));
        }
        result.blocks.push_back(std::move(primers));
    }
    const auto units = static_cast<std::size_t>(first.size());
    for (std::size_t u = 0; u < units; ++u) {
        result.first.push_back(
            index(first[static_cast<R_xlen_t>(u)], result.primers, "a primer"));
        result.second.push_back(index(second[static_cast<R_xlen_t>(u)],
                                      result.primers, "a primer"));
        std::vector<std::uint32_t> patterns;
        for (int p = 0; p < cover.ncol(); ++p) {
            if (cover(static_cast<int>(u), p) == TRUE) {
                patterns.push_back(static_cast<std::uint32_t>(p));
            }
        }
        result.patterns.push_back(std::move(patterns));
    }
    result.weight.assign(weight.begin(), weight.end());
    // R stores the matrix by columns; it is symmetric
    result.energy.assign(energy.begin(), energy.end());
    result.cutoff = cutoff;
    result.capacity = static_cast<std::size_t>(capacity);
    result.balance = balance;
    result.seed = static_cast<std::uint64_t>(
        seed < 0 ? -static_cast<std::int64_t>(seed)
                 : static_cast<std::int64_t>(seed));
    return result;
}

Rcpp::NumericVector cost_vector(const openprimer::PoolCost &cost) {
    Rcpp::NumericVector result(cost.size());
    for (std::size_t i = 0; i < cost.size(); ++i) {
        result[static_cast<R_xlen_t>(i)] = cost[i];
    }
    return result;
}

} // namespace

// The division of blocks of primers into pools. `blocks` is a list of integer
// vectors of primers (from 1); the units are `first` and `second` (a unit of
// one primer has both the same), the logical matrix `cover` (units x patterns)
// says which patterns each amplifies, and `energy` is the worst dimer of each
// two primers. Returns the pool of each block (from 1), the costs and whether
// the timeout or an interrupt stopped the improvement.
// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_divide_pools(
    const Rcpp::List &blocks, const Rcpp::IntegerVector &first,
    const Rcpp::IntegerVector &second, const Rcpp::LogicalMatrix &cover,
    const Rcpp::NumericVector &weight, const Rcpp::NumericMatrix &energy,
    double cutoff, int capacity, bool balance, int seed, double timeout) {
    const openprimer::PoolProblem input =
        problem(blocks, first, second, cover, weight, energy, cutoff, capacity,
                balance, seed);
    openprimer::PoolResult found;
    try {
        found = openprimer::divide_into_pools(input,
                                              openprimer::r::control(timeout));
    } catch (const std::invalid_argument &error) {
        Rcpp::stop("%s", error.what());
    } catch (const std::runtime_error &error) {
        Rcpp::stop("%s", error.what());
    }
    Rcpp::IntegerVector at(static_cast<R_xlen_t>(found.at.size()));
    for (std::size_t i = 0; i < found.at.size(); ++i) {
        at[static_cast<R_xlen_t>(i)] = static_cast<int>(found.at[i]) + 1;
    }
    return Rcpp::List::create(Rcpp::Named("at") = at,
                              Rcpp::Named("pools") =
                                  static_cast<int>(found.pools),
                              Rcpp::Named("cost") = cost_vector(found.cost),
                              Rcpp::Named("interrupted") = found.interrupted);
}

// The costs of an assignment `at` of the blocks to `pools` pools (from 1).
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector rcpp_pool_costs(
    const Rcpp::List &blocks, const Rcpp::IntegerVector &first,
    const Rcpp::IntegerVector &second, const Rcpp::LogicalMatrix &cover,
    const Rcpp::NumericVector &weight, const Rcpp::NumericMatrix &energy,
    double cutoff, const Rcpp::IntegerVector &at, int pools) {
    const openprimer::PoolProblem input = problem(
        blocks, first, second, cover, weight, energy, cutoff, 1 << 20, true, 1);
    std::vector<std::uint32_t> where;
    for (const int pool : at) {
        where.push_back(index(
            pool, static_cast<std::size_t>(pools > 0 ? pools : 0), "a pool"));
    }
    try {
        return cost_vector(openprimer::pool_costs(
            input, where, static_cast<std::size_t>(pools)));
    } catch (const std::invalid_argument &error) {
        Rcpp::stop("%s", error.what());
    }
}
