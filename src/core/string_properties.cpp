#include "core/string_properties.hpp"

#include <algorithm>
#include <bit>
#include <vector>

#include "core/sequence.hpp"

namespace openprimer {

namespace {

constexpr unsigned gc_bases = 2U | 4U;
constexpr std::size_t clamp_window = 5;
constexpr std::size_t longest_wanted_clamp = 3;
// every number of bases a code can stand for, 1 to 4, divides this
constexpr std::size_t twelfths = 12;

// positions in a row, from the 3' end, that pass the test
template <class Test>
std::size_t trailing(const std::vector<BaseMask> &masks, Test test) {
    const std::size_t window = std::min(clamp_window, masks.size());
    std::size_t count = 0;
    while (count < window && test(masks[masks.size() - 1 - count])) {
        ++count;
    }
    return count;
}

std::size_t gc_clamp(const std::vector<BaseMask> &masks) {
    // the longest clamp of any variant: positions that can be G or C
    const std::size_t longest =
        trailing(masks, [](BaseMask mask) { return (mask & gc_bases) != 0; });
    if (longest > longest_wanted_clamp) {
        return longest;
    }
    // the shortest: positions that are G or C in every variant
    return trailing(masks,
                    [](BaseMask mask) { return (mask & ~gc_bases) == 0; });
}

double gc_ratio(const std::vector<BaseMask> &masks) {
    if (masks.empty()) {
        return 0;
    }
    // summed in whole twelfths, so that there is a single rounding
    std::size_t sum = 0;
    for (const BaseMask mask : masks) {
        const auto bases = static_cast<std::size_t>(
            std::popcount(static_cast<unsigned>(mask)));
        const auto gc = static_cast<std::size_t>(
            std::popcount(static_cast<unsigned>(mask) & gc_bases));
        sum += gc * twelfths / bases;
    }
    return static_cast<double>(sum) /
           static_cast<double>(twelfths * masks.size());
}

std::size_t runs(const std::vector<BaseMask> &masks) {
    std::size_t longest = 0;
    for (unsigned base = 0; base < base_count; ++base) {
        std::size_t run = 0;
        for (const BaseMask mask : masks) {
            run = ((mask >> base) & 1U) != 0 ? run + 1 : 0;
            longest = std::max(longest, run);
        }
    }
    return longest;
}

std::size_t repeats(const std::vector<BaseMask> &masks) {
    std::size_t most = 0;
    // copies of the dinucleotide that start at a position and at the next
    // position but one, filled from the end
    std::vector<std::size_t> copies(masks.size() + 2, 0);
    for (unsigned first = 0; first < base_count; ++first) {
        for (unsigned second = 0; second < base_count; ++second) {
            for (std::size_t i = masks.size(); i-- > 0;) {
                const bool here = i + 1 < masks.size() &&
                                  ((masks[i] >> first) & 1U) != 0 &&
                                  ((masks[i + 1] >> second) & 1U) != 0;
                copies[i] = here ? 1 + copies[i + 2] : 0;
                most = std::max(most, copies[i]);
            }
        }
    }
    return most;
}

} // namespace

StringProperties string_properties(std::string_view sequence,
                                   std::string_view name) {
    const std::vector<BaseMask> masks = base_masks(sequence, name);
    return {masks.size(), gc_clamp(masks), gc_ratio(masks), runs(masks),
            repeats(masks)};
}

} // namespace openprimer
