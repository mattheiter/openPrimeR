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

private:
    std::vector<Template> templates_;
    std::vector<std::size_t> offsets_;
    std::array<std::vector<std::uint64_t>, any_base> planes_;
};

// Receives the matches of one primer on one template, ordered by start; every
// such pair with matches is handed over exactly once. Calls come from the
// threads of the pool, in no fixed order, but never two at once with the same
// worker number.
using MatchSink =
    std::function<void(unsigned worker, std::span<const Match> matches)>;

} // namespace openprimer

#endif
