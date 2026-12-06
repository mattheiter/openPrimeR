#ifndef OPENPRIMER_CORE_CANDIDATES_HPP
#define OPENPRIMER_CORE_CANDIDATES_HPP

// Enumeration of primer candidates: every window of the allowed regions of the
// templates at the allowed lengths, without duplicates, with its origin. IUPAC
// codes of the input stay in the candidates; a window whose degeneracy is above
// the limit gives none. The templates arrive oriented (the caller reverse
// complements for the reverse direction), so one path serves both directions.
//
// The result does not depend on the number of threads or the block size: the
// candidates come in the order of their first occurrence (template, position,
// length).

#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

#include "execution.hpp"
#include "matching.hpp"
#include "sequence.hpp"

namespace openprimer {

struct CandidateTemplate {
    std::string_view sequence;
    // positions [begin, end) counted from 0; a window outside the template is
    // never enumerated
    Region region;
};

// inclusive limits on a string property of a candidate
struct PropertyRange {
    double min = -std::numeric_limits<double>::infinity();
    double max = std::numeric_limits<double>::infinity();
    [[nodiscard]] bool unlimited() const noexcept {
        return min == -std::numeric_limits<double>::infinity() &&
               max == std::numeric_limits<double>::infinity();
    }
};

// cheap criteria, applied to every distinct candidate once
struct CandidateLimits {
    PropertyRange gc_ratio;
    PropertyRange gc_clamp;
    PropertyRange runs;
    PropertyRange repeats;
};

// rule: within, the window lies in the region; overlap, it shares a base with
// it; ignore, every window of the template
struct EnumerationOptions {
    std::size_t min_length = 18;
    std::size_t max_length = 25;
    RegionRule rule = RegionRule::within;
    // product of the variants of all positions
    std::uint64_t max_degeneracy = 16;
    CandidateLimits limits;
    // templates processed before their windows are merged into the table;
    // bounds the memory beside the distinct candidates
    std::size_t block_templates = 256;
};

// the distinct candidates, back to back
class CandidateSet {
public:
    [[nodiscard]] std::size_t size() const noexcept {
        return begin_.size() - 1;
    }
    [[nodiscard]] std::size_t length(std::size_t i) const noexcept {
        return begin_[i + 1] - begin_[i];
    }
    // the masks of candidate i
    [[nodiscard]] const BaseMask *masks(std::size_t i) const noexcept {
        return masks_.data() + begin_[i];
    }
    // upper case IUPAC code
    [[nodiscard]] std::string sequence(std::size_t i) const;
    // first template (index in the input) and position (from 0) of a candidate
    [[nodiscard]] std::uint32_t first_template(std::size_t i) const noexcept {
        return first_template_[i];
    }
    [[nodiscard]] std::uint32_t first_position(std::size_t i) const noexcept {
        return first_position_[i];
    }
    // in how many templates the candidate occurs
    [[nodiscard]] std::uint32_t template_count(std::size_t i) const noexcept {
        return template_count_[i];
    }
    // windows seen, with repeats, and distinct ones before the limits
    [[nodiscard]] std::uint64_t windows() const noexcept { return windows_; }
    [[nodiscard]] std::uint64_t distinct() const noexcept { return distinct_; }

private:
    friend CandidateSet
    enumerate_candidates(const std::vector<CandidateTemplate> &,
                         const EnumerationOptions &, ThreadPool &,
                         const Control &);
    std::vector<BaseMask> masks_;
    std::vector<std::size_t> begin_{0};
    std::vector<std::uint32_t> first_template_;
    std::vector<std::uint32_t> first_position_;
    std::vector<std::uint32_t> template_count_;
    std::uint64_t windows_ = 0;
    std::uint64_t distinct_ = 0;
};

// Throws InvalidSequence for a sequence that is not IUPAC,
// std::invalid_argument for lengths of 0, above max_primer_length or in the
// wrong order, and Cancelled or TimedOut as the control says.
CandidateSet
enumerate_candidates(const std::vector<CandidateTemplate> &templates,
                     const EnumerationOptions &options, ThreadPool &pool,
                     const Control &control = {});

} // namespace openprimer

#endif
