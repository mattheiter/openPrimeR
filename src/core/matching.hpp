#ifndef OPENPRIMER_CORE_MATCHING_HPP
#define OPENPRIMER_CORE_MATCHING_HPP

// The rules that say where a primer matches a template. Every search of the
// core follows them; tests/cpp/reference_matcher.cpp spells them out position
// by position and the faster searches are compared with it.
//
// A site is a start position on an oriented template at which the whole primer
// lies on the template; there are no insertions or deletions. A position
// matches if the primer and the template code share a base, so a degenerate
// primer matches wherever one of its variants does. A site counts if
//  - at most max_mismatches positions do not match,
//  - none of the positions required at the primer's 3' end is among them,
//  - the template window holds at most max_template_n times N,
//  - the window meets the region rule for the template's allowed region.

#include <cstddef>
#include <cstdint>

#include "core/sequence.hpp"

namespace openprimer {

enum class RegionRule : std::uint8_t {
    within,  // the whole primer lies in the allowed region
    overlap, // at least one primer position lies in the allowed region
    ignore   // every site of the template
};

struct SearchRules {
    std::size_t max_mismatches = 0;
    // bit j: the position j bases from the 3' end must match; bit 0 is the last
    std::uint64_t required_3prime = 0;
    // a window with more positions that are N is not a site
    std::size_t max_template_n = 2;
    RegionRule region = RegionRule::within;
};

struct Match {
    std::uint32_t primer = 0;
    std::uint32_t template_index = 0;
    std::uint32_t start = 0;
    // bit i: primer position i, counted from the 5' end, does not match
    std::uint64_t mismatches = 0;
    bool operator==(const Match &) const = default;
};

// the start positions [begin, end) at which a primer of this length lies on the
// template and meets the region rule; begin == end if there are none
Region start_range(std::size_t template_length, Region allowed,
                   std::size_t primer_length, RegionRule rule) noexcept;

// the primer positions that must match, bit i for position i from the 5' end;
// bits of required_3prime beyond the primer are ignored
std::uint64_t required_positions(std::uint64_t required_3prime,
                                 std::size_t primer_length) noexcept;

} // namespace openprimer

#endif
