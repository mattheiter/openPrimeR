#ifndef OPENPRIMER_CORE_SEARCH_HPP
#define OPENPRIMER_CORE_SEARCH_HPP

// What the searches of the core have in common: the templates they search and
// how they hand over what they find.

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <vector>

#include "core/execution.hpp"
#include "core/matching.hpp"
#include "core/sequence.hpp"

namespace openprimer {

// Templates prepared for searching: next to each template, one contiguous bit
// plane per IUPAC code, saying which positions share a base with the code.
// Prepared once, it serves any number of searches.
class TemplateSet {
public:
    // throws InvalidSequence if a template is too long for a Match
    explicit TemplateSet(std::vector<Template> templates);

    [[nodiscard]] std::size_t size() const noexcept {
        return templates_.size();
    }
    [[nodiscard]] const Template &operator[](std::size_t index) const {
        return templates_.at(index);
    }
    // The words of a code's plane (1 to 15) for one template; bit i of word w
    // is position 64 w + i. Positions past the end are zero, and one word
    // follows the word of position length().
    [[nodiscard]] const std::uint64_t *plane(BaseMask code,
                                             std::size_t index) const {
        return planes_.at(code - 1U).data() + offsets_[index];
    }

    // The planes of all templates lie one after the other: bit address(index) +
    // i of plane(code) is position i of the template. words() in all.
    [[nodiscard]] const std::uint64_t *plane(BaseMask code) const {
        return planes_.at(code - 1U).data();
    }
    [[nodiscard]] std::size_t address(std::size_t index) const {
        return offsets_[index] * word_bits;
    }
    [[nodiscard]] std::size_t words() const noexcept {
        return planes_.front().size();
    }

private:
    std::vector<Template> templates_;
    std::vector<std::size_t> offsets_;
    std::array<std::vector<std::uint64_t>, any_base> planes_;
};

// 64 bits of a plane from `position` on; bit i is position + i
inline std::uint64_t plane_window(const std::uint64_t *plane,
                                  std::size_t position) noexcept {
    const std::size_t word = position / word_bits;
    const std::size_t shift = position % word_bits;
    // shifting in two steps keeps a shift of 0 defined
    return (plane[word] >> shift) |
           ((plane[word + 1] << 1U) << (word_bits - 1 - shift));
}

// Receives the matches of one primer on one template, ordered by start; every
// such pair with matches is handed over exactly once. Calls come from the
// threads of the pool, in no fixed order, but never two at once with the same
// worker number.
using MatchSink =
    std::function<void(unsigned worker, std::span<const Match> matches)>;

enum class SearchMethod : std::uint8_t {
    automatic, // the index where it is expected to pay off, else the scan
    scan,
    index // the index for every primer that it can take
};

// Hands all matches of the primers on the templates to the sink. The method
// changes the speed, never the matches.
void search(std::span<const Primer> primers, const TemplateSet &templates,
            const SearchRules &rules, ThreadPool &pool, const MatchSink &sink,
            const Control &control,
            SearchMethod method = SearchMethod::automatic);

// all matches, ordered by primer, template and start; for results that are
// known to fit into memory
std::vector<Match>
search_matches(std::span<const Primer> primers, const TemplateSet &templates,
               const SearchRules &rules, ThreadPool &pool,
               const Control &control,
               SearchMethod method = SearchMethod::automatic);

} // namespace openprimer

#endif
