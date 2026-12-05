#ifndef OPENPRIMER_CORE_SCAN_HPP
#define OPENPRIMER_CORE_SCAN_HPP

// The full search: every primer at every start position that the rules leave.
// Used where an index does not help (many mismatches, few primers). It tests 64
// start positions at once, counting their mismatches in bit-sliced counters.

#include <span>
#include <vector>

#include "core/execution.hpp"
#include "core/search.hpp"

namespace openprimer {

// hands all matches of the primers on the templates to the sink
void scan(std::span<const Primer> primers, const TemplateSet &templates,
          const SearchRules &rules, ThreadPool &pool, const MatchSink &sink,
          const Control &control = {});

// all matches, ordered by primer, template and start; for results that are
// known to fit into memory
std::vector<Match> scan_matches(std::span<const Primer> primers,
                                const TemplateSet &templates,
                                const SearchRules &rules, ThreadPool &pool,
                                const Control &control = {});

} // namespace openprimer

#endif
