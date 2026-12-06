#ifndef OPENPRIMER_CORE_WINDOW_INDEX_HPP
#define OPENPRIMER_CORE_WINDOW_INDEX_HPP

// An index of candidate windows of one length for the question: which windows
// differ from a given sequence in at most d positions? With at most k
// mismatches one of k + 1 disjoint segments of the window matches exactly, so
// only the windows that share a segment with the query need to be compared.
// Nothing is approximated: the answer is that of comparing every window.
//
// A position is a mismatch if the two sets of bases (IUPAC codes) have no base
// in common. A window with ambiguity codes is listed under every key it can
// read, or, if those are too many, in a list that every query goes through.
//
// The index and its answers do not depend on the number of threads.

#include <cstddef>
#include <cstdint>
#include <vector>

#include "candidates.hpp"
#include "execution.hpp"
#include "sequence.hpp"

namespace openprimer {

// longest segment: a key is 2 bits per base in 64 bits
constexpr std::size_t max_segment_length = 32;
// a segment of a window or query with more variants is not expanded
constexpr std::uint64_t max_segment_variants = 4096;

class WindowIndex {
public:
    // Indexes the candidates of `length` in `windows`, for queries of up to
    // max_mismatches. The set has to outlive the index.
    // Throws std::invalid_argument if length is not in 1..max_primer_length,
    // is shorter than max_mismatches + 1 or leaves a segment longer than
    // max_segment_length; Cancelled or TimedOut as the control says.
    WindowIndex(const CandidateSet &windows, std::size_t length,
                std::size_t max_mismatches, ThreadPool &pool,
                const Control &control = {});

    [[nodiscard]] std::size_t length() const noexcept { return length_; }
    [[nodiscard]] std::size_t max_mismatches() const noexcept {
        return max_mismatches_;
    }
    // how many windows are indexed
    [[nodiscard]] std::size_t size() const noexcept { return indexed_; }
    // the indices into the set of the indexed windows, in increasing order
    [[nodiscard]] const std::vector<std::uint32_t> &windows() const noexcept {
        return ids_;
    }
    // bytes of the tables
    [[nodiscard]] std::size_t memory() const noexcept;

    // The indices into the set of all windows of the index with at most
    // `mismatches` mismatches against the `length` masks at `query`, in
    // increasing order; `found` is replaced. Throws std::invalid_argument if
    // mismatches is above max_mismatches or a segment of the query has more
    // than max_segment_variants variants.
    void find(const BaseMask *query, std::size_t mismatches,
              std::vector<std::uint32_t> &found) const;

private:
    struct Entry {
        std::uint64_t key;
        std::uint32_t window;
    };
    struct Segment {
        std::size_t begin;
        std::size_t length;
        std::vector<Entry> entries; // by key, then window
    };

    const CandidateSet *windows_;
    std::size_t length_;
    std::size_t max_mismatches_;
    std::size_t indexed_ = 0;
    std::vector<std::uint32_t> ids_;
    std::vector<Segment> segments_;
    std::vector<std::uint32_t> always_;
};

} // namespace openprimer

#endif
