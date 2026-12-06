#include "merging.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

#include "coverage.hpp"

namespace openprimer {

MergeResult merge_by_coverage(const CandidateSet &windows,
                              const ClusterSet &clusters,
                              const TemplateSet &templates,
                              const MergeOptions &options, ThreadPool &pool,
                              const Control &control) {
    if (options.batch == 0) {
        throw std::invalid_argument("The batch has to be at least 1.");
    }
    MergeResult result;
    const std::size_t total = clusters.size();
    result.keep.assign(total, 0);
    result.covered.assign(total, 0);
    result.leader_covered.assign(total, 0);
    for (std::size_t first = 0; first < total; first += options.batch) {
        const std::size_t count = std::min(options.batch, total - first);
        // the consensus candidates, then their leaders
        std::vector<Primer> primers;
        primers.reserve(2 * count);
        for (std::size_t i = 0; i < count; ++i) {
            primers.emplace_back(clusters.sequence(first + i), "consensus");
        }
        for (std::size_t i = 0; i < count; ++i) {
            primers.emplace_back(windows.sequence(clusters.leader(first + i)),
                                 "leader");
        }
        const CoverageMatrix matrix =
            find_coverage(primers, templates, options.rules, pool,
                          options.max_bytes, {}, control);
        for (std::size_t i = 0; i < count; ++i) {
            const auto merged = static_cast<std::uint32_t>(matrix.count(i));
            const auto led =
                static_cast<std::uint32_t>(matrix.count(count + i));
            result.covered[first + i] = merged;
            result.leader_covered[first + i] = led;
            if (merged > led) {
                result.keep[first + i] = 1;
                ++result.kept;
            }
        }
    }
    return result;
}

} // namespace openprimer
