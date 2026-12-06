#ifndef OPENPRIMER_CORE_CLUSTERS_HPP
#define OPENPRIMER_CORE_CLUSTERS_HPP

// Clusters of candidate windows of one length, and one consensus candidate for
// each. Leader clustering: the windows are taken in the order of the number of
// templates they occur in (most first, then by index); a window that is not in
// a cluster yet leads a new one that holds all free windows within the allowed
// mismatches of it. The consensus has at each position every base that makes
// up at least a minimal share of the weight of the cluster, and always the
// most frequent one; the rarest further bases are dropped while the degeneracy
// is above the limit.
//
// The clusters and consensus candidates do not depend on the number of
// threads.

#include <cstddef>
#include <cstdint>
#include <vector>

#include "candidates.hpp"
#include "execution.hpp"
#include "sequence.hpp"
#include "window_index.hpp"

namespace openprimer {

struct ClusterOptions {
    // of a member to its leader; at most the mismatches of the index
    std::size_t max_mismatches = 2;
    // of the weight of a cluster that a further base needs at a position
    double min_base_share = 0.10;
    std::uint64_t max_degeneracy = 16;
    // positions at the 3' end (the last ones) that keep the most frequent base
    // only; the primers are oriented, so these are the last for both directions
    std::size_t single_3prime = 1;
    // leaders looked up in parallel before their clusters are formed one by
    // one; bounds the work that a cluster formed in between makes useless
    std::size_t batch = 256;
};

// the consensus candidates of the clusters of two or more windows, back to back
class ClusterSet {
public:
    [[nodiscard]] std::size_t size() const noexcept { return members_.size(); }
    [[nodiscard]] std::size_t length() const noexcept { return length_; }
    [[nodiscard]] const BaseMask *masks(std::size_t i) const noexcept {
        return masks_.data() + i * length_;
    }
    [[nodiscard]] std::string sequence(std::size_t i) const;
    // index into the set of the leading window
    [[nodiscard]] std::uint32_t leader(std::size_t i) const noexcept {
        return leader_[i];
    }
    // windows in the cluster
    [[nodiscard]] std::uint32_t members(std::size_t i) const noexcept {
        return members_[i];
    }
    // sum of the template counts of the members
    [[nodiscard]] std::uint64_t weight(std::size_t i) const noexcept {
        return weight_[i];
    }
    // Variants of the consensus beyond those of member windows that lie inside
    // it: the sequences that the merge adds. An upper bound when members carry
    // ambiguity codes themselves.
    [[nodiscard]] std::uint64_t added_variants(std::size_t i) const noexcept {
        return added_[i];
    }
    // clusters formed, with the single windows
    [[nodiscard]] std::size_t clusters() const noexcept { return clusters_; }

private:
    friend ClusterSet cluster_windows(const CandidateSet &, const WindowIndex &,
                                      const ClusterOptions &, ThreadPool &,
                                      const Control &);
    std::size_t length_ = 0;
    std::vector<BaseMask> masks_;
    std::vector<std::uint32_t> leader_;
    std::vector<std::uint32_t> members_;
    std::vector<std::uint64_t> weight_;
    std::vector<std::uint64_t> added_;
    std::size_t clusters_ = 0;
};

// Throws std::invalid_argument for more mismatches than the index has, a share
// outside [0, 1], a degeneracy of 0 or a batch of 0; Cancelled or TimedOut as
// the control says. Consensus candidates equal to an earlier one are left out.
ClusterSet cluster_windows(const CandidateSet &windows,
                           const WindowIndex &index,
                           const ClusterOptions &options, ThreadPool &pool,
                           const Control &control = {});

} // namespace openprimer

#endif
