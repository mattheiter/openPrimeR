#ifndef OPENPRIMER_CORE_LOCAL_SEARCH_HPP
#define OPENPRIMER_CORE_LOCAL_SEARCH_HPP

// Local search on a finished set (roadmap section 4.2).
//
// Greedy never revisits a pick, so early picks can turn out unneeded. The
// search first drops every primer whose templates the others cover, then
// repeats: remove part of the set at random, refill it greedily with some
// random weight on the candidates, prune, and keep the result if it is no
// worse. A pass of swaps replaces a primer by a cheaper or better binding
// candidate that covers every template only that primer covers.
//
// Sets are compared by size, then total cost, then the sum of the binding
// qualities of the covered templates. Coverage never drops: the covered
// templates of the result contain those of the set it started from, the set
// is valid at every moment, and a fixed seed gives the same result.

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "core/coverage.hpp"
#include "core/execution.hpp"
#include "core/greedy.hpp"

namespace openprimer {

struct LocalSearchOptions {
    std::uint64_t seed = 1;
    std::size_t max_iterations = 100; // of removing and refilling
    double remove_share = 0.3;        // of the set, at least one primer
    double noise = 0.2;               // random relative weight in a refill
    double beta = 0;                  // as in GreedyOptions
    PrepareFn prepare;                // as in GreedyOptions
    DecideFn decide;                  // as in GreedyOptions
};

struct LocalSearchResult {
    std::vector<std::size_t> set;
    std::size_t covered = 0;
    double cost = 0;    // the sum of the costs of the set
    double quality = 0; // the sum of the best quality of each covered template
    std::size_t iterations = 0;
    std::size_t improvements = 0; // iterations that found a better set
    std::size_t dropped = 0;      // redundant primers of the first pruning
    std::size_t swaps = 0;
    bool interrupted = false;
};

// `cost` is the cost of each candidate (for example lambda * P plus other
// penalties, 0 or more); `allowed` marks the candidates that passed the hard
// gates (empty for all). The start set must consist of allowed candidates. The
// quality is asked for only if options.beta > 0.
LocalSearchResult local_search(const CoverageMatrix &coverage,
                               std::span<const double> cost,
                               std::span<const std::uint8_t> allowed,
                               const QualityFn &quality,
                               std::span<const std::size_t> start,
                               const LocalSearchOptions &options,
                               ThreadPool &pool, const Control &control = {});

} // namespace openprimer

#endif
