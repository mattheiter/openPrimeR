#ifndef OPENPRIMER_CORE_MERGING_HPP
#define OPENPRIMER_CORE_MERGING_HPP

// Coverage-driven merging: the consensus candidate of a cluster is kept only if
// it covers more templates than the window that leads the cluster, the one
// present in most templates. Coverage is that of the search of the core with
// the given rules, so a merged primer is judged as it will be used.

#include <cstddef>
#include <cstdint>
#include <vector>

#include "candidates.hpp"
#include "clusters.hpp"
#include "execution.hpp"
#include "search.hpp"

namespace openprimer {

struct MergeOptions {
    SearchRules rules;
    // the coverage rows of one batch of clusters must fit into this
    std::size_t max_bytes = std::size_t{1} << 30;
    // clusters searched together
    std::size_t batch = 4096;
};

struct MergeResult {
    // per cluster of the ClusterSet: 1 if the consensus is kept
    std::vector<std::uint8_t> keep;
    // templates covered by the consensus and by the leader of each cluster
    std::vector<std::uint32_t> covered;
    std::vector<std::uint32_t> leader_covered;
    std::size_t kept = 0;
};

// Throws std::invalid_argument for a batch of 0 or clusters of another length
// than the templates allow, ResultTooLarge if a batch does not fit into
// max_bytes, Cancelled or TimedOut as the control says. The result does not
// depend on the number of threads.
MergeResult merge_by_coverage(const CandidateSet &windows,
                              const ClusterSet &clusters,
                              const TemplateSet &templates,
                              const MergeOptions &options, ThreadPool &pool,
                              const Control &control = {});

} // namespace openprimer

#endif
