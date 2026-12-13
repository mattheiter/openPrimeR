#ifndef OPENPRIMER_CORE_GREEDY_HPP
#define OPENPRIMER_CORE_GREEDY_HPP

// Greedy selection of primers (roadmap section 4.2).
//
// Each step takes the candidate with the largest gain: the weight of its
// penalty, factor = exp(-lambda * (P + Q)), times the sum over the templates it
// newly covers of 1 + beta * q, where q in [0, 1] is the binding quality of the
// covering event. The weights belong to the pair of candidate and template and
// do not change as the set grows, so the gain of a candidate can only shrink:
// the lazy evaluation picks exactly what an evaluation of every candidate at
// every step picks, ties going to the lower index.
//
// Every step adds coverage or the selection stops, so it ends after at most as
// many steps as there are templates. A rejected candidate is never selected.
// The qualities are asked for only for candidates that can win.

#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <vector>

#include "core/coverage.hpp"
#include "core/execution.hpp"

namespace openprimer {

// the binding quality of a candidate on a template it covers, in [0, 1]
using QualityFn = std::function<double(std::size_t primer, std::size_t tmpl)>;

// Called before the qualities of a candidate on some templates are asked for
// one by one, so that they can be computed together; may be empty.
using PrepareFn = std::function<void(std::size_t primer,
                                     std::span<const std::uint32_t> templates)>;

// For a coverage whose rows are upper bounds until they are decided
// (core/lazy_coverage.hpp): makes the rows of these candidates exact on the
// templates in `wanted` (as a row; empty for all). It may only remove pairs.
// Empty for a coverage that is exact.
using DecideFn = std::function<void(std::span<const std::size_t> primers,
                                    std::span<const std::uint64_t> wanted)>;

struct GreedyOptions {
    double beta = 0; // weight of the binding quality; 0 asks for no quality
    // the share of all templates to cover; the selection stops when reached
    double required = 1.0;
    std::size_t max_primers = 0; // 0 for no limit
    // evaluate every candidate at every step: the reference of the tests
    bool exhaustive = false;
    // templates that are covered already (one bit each, as in a row of the
    // coverage); empty for none. The selection adds to them.
    std::span<const std::uint64_t> already;
    PrepareFn prepare;
    // With it, the result is that of the exact coverage: a candidate is decided
    // on the templates not covered yet when it could be picked, and on all
    // templates when it is picked.
    DecideFn decide;
};

enum class GreedyStop : std::uint8_t {
    complete,    // every template that some candidate covers is covered
    target,      // the required share is covered
    max_primers, // the limit was reached before the target
    interrupted  // cancelled or out of time; the picks so far are valid
};

struct GreedyPick {
    std::size_t primer = 0;
    double gain = 0;
    std::size_t new_templates = 0;
    std::size_t covered = 0; // templates covered after this pick, including
                             // those covered already
};

struct GreedyResult {
    std::vector<GreedyPick> picks;
    GreedyStop stop = GreedyStop::complete;
    // covered by some candidate that is allowed; if the selection was
    // interrupted before all of them were decided, an upper bound of that
    std::size_t coverable = 0;
    std::vector<bool> covered;   // per template, after the last pick
    std::size_t evaluations = 0; // exact gains computed
};

// `factor` has one weight per candidate (use 1 for none); `allowed` marks the
// candidates that pass the hard gates (empty for all); `quality` is called only
// if options.beta > 0, from the calling thread. `pool` computes the first
// bounds.
GreedyResult greedy_select(const CoverageMatrix &coverage,
                           std::span<const double> factor,
                           std::span<const std::uint8_t> allowed,
                           const QualityFn &quality,
                           const GreedyOptions &options, ThreadPool &pool,
                           const Control &control = {});

} // namespace openprimer

#endif
