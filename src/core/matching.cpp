#include "core/matching.hpp"

#include <algorithm>

namespace openprimer {

Region start_range(std::size_t template_length, Region allowed,
                   std::size_t primer_length, RegionRule rule) noexcept {
    if (primer_length == 0 || primer_length > template_length) {
        return {};
    }
    // one past the last start at which the primer still lies on the template
    std::size_t end = template_length - primer_length + 1;
    std::size_t begin = 0;
    if (rule == RegionRule::within) {
        if (allowed.end - allowed.begin < primer_length) {
            return {};
        }
        begin = allowed.begin;
        end = std::min(end, allowed.end - primer_length + 1);
    } else if (rule == RegionRule::overlap) {
        if (allowed.begin == allowed.end) {
            return {};
        }
        // the primer's last position reaches the region, its first is not past
        // it
        begin = allowed.begin >= primer_length
                    ? allowed.begin - primer_length + 1
                    : 0;
        end = std::min(end, allowed.end);
    }
    return begin < end ? Region{begin, end} : Region{};
}

std::uint64_t required_positions(std::uint64_t required_3prime,
                                 std::size_t primer_length) noexcept {
    std::uint64_t result = 0;
    const std::size_t length = std::min(primer_length, max_primer_length);
    for (std::size_t from_end = 0; from_end < length; ++from_end) {
        result |= ((required_3prime >> from_end) & 1U)
                  << (length - 1 - from_end);
    }
    return result;
}

} // namespace openprimer
