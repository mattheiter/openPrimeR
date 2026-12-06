#include "window_index.hpp"

#include <algorithm>
#include <bit>
#include <stdexcept>
#include <string>

namespace openprimer {

namespace {

// the number of variants of masks [begin, begin + length), saturating
std::uint64_t variants(const BaseMask *masks, std::size_t begin,
                       std::size_t length) {
    std::uint64_t count = 1;
    for (std::size_t i = begin; i < begin + length; ++i) {
        count *= static_cast<std::uint64_t>(std::popcount(masks[i]));
        if (count > max_segment_variants) {
            return max_segment_variants + 1;
        }
    }
    return count;
}

// the keys of all variants of the segment, in `keys`
void expand(const BaseMask *masks, std::size_t begin, std::size_t length,
            std::vector<std::uint64_t> &keys) {
    keys.assign(1, 0);
    std::vector<std::uint64_t> next;
    for (std::size_t i = begin; i < begin + length; ++i) {
        next.clear();
        for (const std::uint64_t key : keys) {
            for (std::uint64_t base = 0; base < 4; ++base) {
                if ((masks[i] & (1U << base)) != 0) {
                    next.push_back((key << 2) | base);
                }
            }
        }
        keys.swap(next);
    }
}

bool before(const std::uint64_t key_a, const std::uint32_t window_a,
            const std::uint64_t key_b, const std::uint32_t window_b) {
    return key_a != key_b ? key_a < key_b : window_a < window_b;
}

} // namespace

WindowIndex::WindowIndex(const CandidateSet &windows, std::size_t length,
                         std::size_t max_mismatches, ThreadPool &pool,
                         const Control &control)
    : windows_(&windows), length_(length), max_mismatches_(max_mismatches) {
    if (length == 0 || length > max_primer_length) {
        throw std::invalid_argument("The window length has to be 1 to " +
                                    std::to_string(max_primer_length) + ".");
    }
    const std::size_t parts = max_mismatches + 1;
    if (length < parts) {
        throw std::invalid_argument(
            "The windows are too short for that many mismatches.");
    }
    if ((length + parts - 1) / parts > max_segment_length) {
        throw std::invalid_argument(
            "The segments of the windows are too long: allow more "
            "mismatches.");
    }
    segments_.resize(parts);
    std::size_t begin = 0;
    for (std::size_t s = 0; s < parts; ++s) {
        segments_[s].begin = begin;
        segments_[s].length = length / parts + (s < length % parts ? 1 : 0);
        begin += segments_[s].length;
    }
    std::vector<std::uint32_t> &ids = ids_;
    for (std::size_t i = 0; i < windows.size(); ++i) {
        if (windows.length(i) == length) {
            ids.push_back(static_cast<std::uint32_t>(i));
        }
    }
    indexed_ = ids.size();
    // a window with a too variable segment is looked at by every query
    std::vector<std::uint8_t> crowded(ids.size(), 0);
    pool.parallel_for(
        ids.size(), 4096,
        [&](const Chunk &part) {
            for (std::size_t i = part.begin; i < part.end; ++i) {
                const BaseMask *masks = windows.masks(ids[i]);
                for (const Segment &segment : segments_) {
                    if (variants(masks, segment.begin, segment.length) >
                        max_segment_variants) {
                        crowded[i] = 1;
                    }
                }
            }
        },
        control);
    for (std::size_t i = 0; i < ids.size(); ++i) {
        if (crowded[i] != 0) {
            always_.push_back(ids[i]);
        }
    }
    pool.parallel_for(
        parts, 1,
        [&](const Chunk &part) {
            std::vector<std::uint64_t> keys;
            for (std::size_t s = part.begin; s < part.end; ++s) {
                Segment &segment = segments_[s];
                segment.entries.reserve(ids.size());
                for (std::size_t i = 0; i < ids.size(); ++i) {
                    if (crowded[i] != 0) {
                        continue;
                    }
                    if (i % 4096 == 0 && part.stop.requested()) {
                        return;
                    }
                    expand(windows.masks(ids[i]), segment.begin, segment.length,
                           keys);
                    for (const std::uint64_t key : keys) {
                        segment.entries.push_back({key, ids[i]});
                    }
                }
                std::sort(segment.entries.begin(), segment.entries.end(),
                          [](const Entry &a, const Entry &b) {
                              return before(a.key, a.window, b.key, b.window);
                          });
                // a window with two variants of one key is listed once
                segment.entries.erase(
                    std::unique(segment.entries.begin(), segment.entries.end(),
                                [](const Entry &a, const Entry &b) {
                                    return a.key == b.key &&
                                           a.window == b.window;
                                }),
                    segment.entries.end());
                segment.entries.shrink_to_fit();
            }
        },
        control);
}

std::size_t WindowIndex::memory() const noexcept {
    std::size_t bytes =
        (always_.capacity() + ids_.capacity()) * sizeof(std::uint32_t);
    for (const Segment &segment : segments_) {
        bytes += segment.entries.capacity() * sizeof(Entry);
    }
    return bytes;
}

void WindowIndex::find(const BaseMask *query, std::size_t mismatches,
                       std::vector<std::uint32_t> &found) const {
    if (mismatches > max_mismatches_) {
        throw std::invalid_argument(
            "More mismatches than the index was made for.");
    }
    found.clear();
    std::vector<std::uint64_t> keys;
    for (const Segment &segment : segments_) {
        if (variants(query, segment.begin, segment.length) >
            max_segment_variants) {
            throw std::invalid_argument(
                "A segment of the query has too many variants.");
        }
        expand(query, segment.begin, segment.length, keys);
        for (const std::uint64_t key : keys) {
            auto it = std::lower_bound(
                segment.entries.begin(), segment.entries.end(), key,
                [](const Entry &entry, std::uint64_t value) {
                    return entry.key < value;
                });
            for (; it != segment.entries.end() && it->key == key; ++it) {
                found.push_back(it->window);
            }
        }
    }
    found.insert(found.end(), always_.begin(), always_.end());
    std::sort(found.begin(), found.end());
    found.erase(std::unique(found.begin(), found.end()), found.end());
    std::size_t kept = 0;
    for (const std::uint32_t window : found) {
        const BaseMask *masks = windows_->masks(window);
        std::size_t wrong = 0;
        for (std::size_t i = 0; i < length_ && wrong <= mismatches; ++i) {
            wrong += (masks[i] & query[i]) == 0 ? 1 : 0;
        }
        if (wrong <= mismatches) {
            found[kept++] = window;
        }
    }
    found.resize(kept);
}

} // namespace openprimer
