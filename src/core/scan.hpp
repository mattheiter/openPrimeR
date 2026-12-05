#ifndef OPENPRIMER_CORE_SCAN_HPP
#define OPENPRIMER_CORE_SCAN_HPP

// The full search: every primer at every start position that the rules leave.
// Used where an index does not help (many mismatches, few primers). It tests 64
// start positions at once, counting their mismatches in bit-sliced counters.

#include <cstdint>
#include <span>

#include "core/execution.hpp"
#include "core/search.hpp"

namespace openprimer {

// hands all matches of the selected primers on the templates to the sink; a
// match names a primer by its position in `primers`
void scan_selected(std::span<const Primer> primers,
                   std::span<const std::uint32_t> selected,
                   const TemplateSet &templates, const SearchRules &rules,
                   ThreadPool &pool, const MatchSink &sink,
                   const Control &control = {});

} // namespace openprimer

#endif
