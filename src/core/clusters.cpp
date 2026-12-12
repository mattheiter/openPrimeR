#include "clusters.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <numeric>
#include <stdexcept>
#include <limits>
#include <string>
#include <unordered_set>

namespace openprimer {

namespace {

// a product that stops growing at the largest number: more variants than that
// are over any limit, and a wrapped product would look small
std::uint64_t saturated_times(std::uint64_t product, std::uint64_t factor) {
    constexpr auto largest = std::numeric_limits<std::uint64_t>::max();
    return (factor != 0 && product > largest / factor) ? largest
                                                       : product * factor;
}

std::uint64_t degeneracy_of(const std::vector<BaseMask> &masks) {
    std::uint64_t product = 1;
    for (const BaseMask mask : masks) {
        product = saturated_times(product,
                                  static_cast<std::uint64_t>(std::popcount(mask)));
    }
    return product;
}

// the consensus of the windows `members`, weighted by their template counts
std::vector<BaseMask> consensus(const CandidateSet &windows, std::size_t length,
                                const std::uint32_t *members, std::size_t count,
                                const ClusterOptions &options,
                                std::uint64_t &weight, std::uint64_t &added) {
    std::vector<std::array<double, 4>> share(length);
    for (auto &position : share) {
        position = {0, 0, 0, 0};
    }
    double total = 0;
    weight = 0;
    for (std::size_t m = 0; m < count; ++m) {
        const std::uint32_t id = members[m];
        const double w = windows.template_count(id);
        weight += windows.template_count(id);
        total += w;
        const BaseMask *masks = windows.masks(id);
        for (std::size_t i = 0; i < length; ++i) {
            const double part = w / std::popcount(masks[i]);
            for (unsigned base = 0; base < 4; ++base) {
                if ((masks[i] & (1U << base)) != 0) {
                    share[i][base] += part;
                }
            }
        }
    }
    std::vector<BaseMask> result(length, 0);
    for (std::size_t i = 0; i < length; ++i) {
        unsigned best = 0;
        for (unsigned base = 1; base < 4; ++base) {
            if (share[i][base] > share[i][best]) {
                best = base;
            }
        }
        result[i] = static_cast<BaseMask>(1U << best);
        for (unsigned base = 0; base < 4; ++base) {
            if (share[i][base] >= options.min_base_share * total &&
                share[i][base] > 0) {
                result[i] = static_cast<BaseMask>(result[i] | (1U << base));
            }
        }
    }
    const std::size_t fixed = std::min(options.single_3prime, length);
    for (std::size_t i = length - fixed; i < length; ++i) {
        unsigned best = 0;
        for (unsigned base = 1; base < 4; ++base) {
            if (share[i][base] > share[i][best]) {
                best = base;
            }
        }
        result[i] = static_cast<BaseMask>(1U << best);
    }
    while (degeneracy_of(result) > options.max_degeneracy) {
        // drop the rarest base that is not the only one of its position; the
        // first of equally rare ones
        std::size_t drop_position = length;
        unsigned drop_base = 0;
        double rarest = 0;
        for (std::size_t i = 0; i < length; ++i) {
            if (std::popcount(result[i]) < 2 || i >= length - fixed) {
                continue;
            }
            for (unsigned base = 0; base < 4; ++base) {
                if ((result[i] & (1U << base)) != 0 &&
                    (drop_position == length || share[i][base] < rarest)) {
                    drop_position = i;
                    drop_base = base;
                    rarest = share[i][base];
                }
            }
        }
        result[drop_position] =
            static_cast<BaseMask>(result[drop_position] & ~(1U << drop_base));
    }
    // the variants of the consensus that members already have
    std::uint64_t known = 0;
    for (std::size_t m = 0; m < count; ++m) {
        const BaseMask *masks = windows.masks(members[m]);
        std::uint64_t variants = 1;
        for (std::size_t i = 0; i < length && variants != 0; ++i) {
            if ((masks[i] & ~result[i]) != 0) {
                variants = 0;
            } else {
                variants = saturated_times(
                    variants, static_cast<std::uint64_t>(std::popcount(masks[i])));
            }
        }
        known += variants;
    }
    const std::uint64_t all = degeneracy_of(result);
    added = known >= all ? 0 : all - known;
    return result;
}

} // namespace

std::string ClusterSet::sequence(std::size_t i) const {
    std::string text;
    text.reserve(length_);
    const BaseMask *m = masks(i);
    for (std::size_t k = 0; k < length_; ++k) {
        text.push_back(base_symbol(m[k]));
    }
    return text;
}

ClusterSet cluster_windows(const CandidateSet &windows,
                           const WindowIndex &index,
                           const ClusterOptions &options, ThreadPool &pool,
                           const Control &control) {
    if (options.max_mismatches > index.max_mismatches()) {
        throw std::invalid_argument(
            "More mismatches than the index was made for.");
    }
    if (options.min_base_share < 0 || options.min_base_share > 1) {
        throw std::invalid_argument("The base share is between 0 and 1.");
    }
    if (options.max_degeneracy == 0 || options.batch == 0) {
        throw std::invalid_argument(
            "The degeneracy and the batch have to be at least 1.");
    }
    ClusterSet result;
    result.length_ = index.length();
    // most templates first, then the lower index
    std::vector<std::uint32_t> order = index.windows();
    std::sort(order.begin(), order.end(),
              [&](std::uint32_t a, std::uint32_t b) {
                  const auto count_a = windows.template_count(a);
                  const auto count_b = windows.template_count(b);
                  return count_a != count_b ? count_a > count_b : a < b;
              });
    std::vector<std::uint8_t> taken(windows.size(), 0);
    // the clusters back to back: leader first
    std::vector<std::uint32_t> member_list;
    std::vector<std::size_t> cluster_begin{0};
    std::size_t position = 0;
    std::vector<std::uint32_t> batch;
    std::vector<std::vector<std::uint32_t>> neighbours;
    while (position < order.size()) {
        batch.clear();
        while (position < order.size() && batch.size() < options.batch) {
            if (taken[order[position]] == 0) {
                batch.push_back(order[position]);
            }
            ++position;
        }
        neighbours.resize(batch.size());
        pool.parallel_for(
            batch.size(), 1,
            [&](const Chunk &part) {
                for (std::size_t b = part.begin; b < part.end; ++b) {
                    index.find(windows.masks(batch[b]), options.max_mismatches,
                               neighbours[b]);
                }
            },
            control);
        for (std::size_t b = 0; b < batch.size(); ++b) {
            if (taken[batch[b]] != 0) {
                continue;
            }
            taken[batch[b]] = 1;
            member_list.push_back(batch[b]);
            for (const std::uint32_t id : neighbours[b]) {
                if (taken[id] == 0) {
                    taken[id] = 1;
                    member_list.push_back(id);
                }
            }
            cluster_begin.push_back(member_list.size());
        }
    }
    result.clusters_ = cluster_begin.size() - 1;
    std::vector<std::size_t> multiple;
    for (std::size_t c = 0; c < result.clusters_; ++c) {
        if (cluster_begin[c + 1] - cluster_begin[c] > 1) {
            multiple.push_back(c);
        }
    }
    std::vector<std::vector<BaseMask>> made(multiple.size());
    std::vector<std::uint64_t> weights(multiple.size());
    std::vector<std::uint64_t> added(multiple.size());
    pool.parallel_for(
        multiple.size(), 64,
        [&](const Chunk &part) {
            for (std::size_t i = part.begin; i < part.end; ++i) {
                const std::size_t c = multiple[i];
                made[i] = consensus(windows, index.length(),
                                    member_list.data() + cluster_begin[c],
                                    cluster_begin[c + 1] - cluster_begin[c],
                                    options, weights[i], added[i]);
            }
        },
        control);
    std::unordered_set<std::string> seen;
    seen.reserve(multiple.size());
    for (std::size_t i = 0; i < multiple.size(); ++i) {
        std::string key(made[i].begin(), made[i].end());
        if (!seen.insert(std::move(key)).second) {
            continue;
        }
        const std::size_t c = multiple[i];
        result.masks_.insert(result.masks_.end(), made[i].begin(),
                             made[i].end());
        result.leader_.push_back(member_list[cluster_begin[c]]);
        result.members_.push_back(static_cast<std::uint32_t>(
            cluster_begin[c + 1] - cluster_begin[c]));
        result.weight_.push_back(weights[i]);
        result.added_.push_back(added[i]);
    }
    return result;
}

} // namespace openprimer
