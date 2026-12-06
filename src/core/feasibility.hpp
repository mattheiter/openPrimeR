#ifndef OPENPRIMER_CORE_FEASIBILITY_HPP
#define OPENPRIMER_CORE_FEASIBILITY_HPP

// What a design can reach, before and after it (roadmap section 4.5): a lower
// bound of the number of primers, the best subsets of a delivered set for each
// smaller size, and why templates stay uncovered.

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "core/coverage.hpp"
#include "core/execution.hpp"

namespace openprimer {

struct IndependentBound {
    std::size_t size = 0;               // the lower bound
    std::vector<std::size_t> templates; // templates no two of which share
                                        // an allowed candidate
};

// A lower bound of the number of primers that cover the templates of
// `universe` (one bit per template; empty for all): a set of templates of which
// no two are covered by one allowed candidate. Greedy, the templates with the
// fewest candidates first, so it is a bound and not the best bound. Candidates
// with `allowed` 0 are ignored (empty for all).
IndependentBound independent_bound(const CoverageMatrix &coverage,
                                   std::span<const std::uint8_t> allowed,
                                   std::span<const std::uint64_t> universe,
                                   ThreadPool &pool,
                                   const Control &control = {});

struct SubsetOptions {
    // sets up to this many primers are searched completely
    std::size_t exact_limit = 20;
};

struct SubsetResult {
    std::size_t size = 0;
    std::vector<std::size_t> members; // candidates, in the order of the set
    std::size_t covered = 0;
    double merit = 0;   // the sum of the merits of the members
    bool exact = false; // the best of all subsets of this size
};

// For each size from 1 to the size of the set, the subset that covers the most
// templates; of those the one with the largest sum of `merit` (one value per
// member of the set, larger is better, empty for 0). Exact for sets of up to
// options.exact_limit primers, otherwise the best found by greedy selection and
// swaps, marked as not exact.
std::vector<SubsetResult> best_subsets(const CoverageMatrix &coverage,
                                       std::span<const std::size_t> set,
                                       std::span<const double> merit,
                                       const SubsetOptions &options,
                                       const Control &control = {});

enum class Why : std::uint8_t {
    covered,      // the set covers it
    no_candidate, // no candidate covers it, whatever the gates
    rejected,     // only candidates that failed a gate cover it
    not_selected  // an allowed candidate covers it; the target or the limit
                  // stopped the selection
};

struct Unreached {
    std::vector<Why> why;                 // per template
    std::vector<std::size_t> unlocked;    // per reason: templates that
                                          // candidates rejected for it alone
                                          // would cover
    std::vector<std::int32_t> top_reason; // per template, -1 if none
};

// `reason` has one code per candidate: -1 if it passed the gates, otherwise the
// number of the first gate it failed (below `reasons`). `covered` marks the
// templates the set covers.
Unreached explain_uncovered(const CoverageMatrix &coverage,
                            std::span<const std::int32_t> reason,
                            std::size_t reasons,
                            std::span<const std::uint64_t> covered);

} // namespace openprimer

#endif
