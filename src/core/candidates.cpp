#include "candidates.hpp"

#include <algorithm>
#include <cstring>
#include <stdexcept>

#include "string_properties.hpp"

namespace openprimer {

namespace {

constexpr std::size_t shard_bits = 6;
constexpr std::size_t shard_count = std::size_t{1} << shard_bits;

struct Record {
    std::uint64_t hash;
    std::uint32_t template_index;
    std::uint32_t position;
    std::uint32_t length;
};

bool before(const Record &a, const Record &b) {
    if (a.template_index != b.template_index) {
        return a.template_index < b.template_index;
    }
    if (a.position != b.position) {
        return a.position < b.position;
    }
    return a.length < b.length;
}

struct Entry {
    std::uint64_t hash;
    std::size_t offset;
    std::uint32_t first_template;
    std::uint32_t first_position;
    std::uint32_t count;
    std::uint32_t last_template;
    std::uint32_t length;
};

std::uint64_t hash_masks(const BaseMask *masks, std::size_t length) {
    std::uint64_t h = 1469598103934665603ULL ^ length;
    for (std::size_t i = 0; i < length; ++i) {
        h = (h ^ masks[i]) * 1099511628211ULL;
    }
    h ^= h >> 32;
    h *= 0x9E3779B97F4A7C15ULL;
    h ^= h >> 29;
    return h;
}

// the distinct candidates whose hash falls into one shard
class Shard {
public:
    // Records arrive ordered by origin, so the first one of a candidate is its
    // origin.
    void insert(const Record &record, const BaseMask *masks) {
        if ((entries_.size() + 1) * 2 > slots_.size()) {
            grow();
        }
        const std::size_t mask = slots_.size() - 1;
        std::size_t slot = slot_of(record.hash, mask);
        while (slots_[slot] != empty) {
            Entry &entry = entries_[slots_[slot]];
            if (entry.hash == record.hash && entry.length == record.length &&
                std::memcmp(arena_.data() + entry.offset, masks,
                            record.length) == 0) {
                if (entry.last_template != record.template_index) {
                    ++entry.count;
                    entry.last_template = record.template_index;
                }
                return;
            }
            slot = (slot + 1) & mask;
        }
        slots_[slot] = static_cast<std::uint32_t>(entries_.size());
        entries_.push_back({record.hash, arena_.size(), record.template_index,
                            record.position, 1, record.template_index,
                            record.length});
        arena_.insert(arena_.end(), masks, masks + record.length);
    }
    [[nodiscard]] const std::vector<Entry> &entries() const { return entries_; }
    [[nodiscard]] const BaseMask *masks(const Entry &entry) const {
        return arena_.data() + entry.offset;
    }

private:
    static constexpr std::uint32_t empty = 0xFFFFFFFFu;
    // The shard is the hash modulo the number of shards, so those low bits
    // are alike in a table; the slot comes from the bits above them.
    static std::size_t slot_of(std::uint64_t hash, std::size_t mask) {
        return static_cast<std::size_t>(hash >> shard_bits) & mask;
    }
    void grow() {
        const std::size_t size = slots_.empty() ? 1024 : slots_.size() * 2;
        slots_.assign(size, empty);
        for (std::size_t i = 0; i < entries_.size(); ++i) {
            std::size_t slot = slot_of(entries_[i].hash, size - 1);
            while (slots_[slot] != empty) {
                slot = (slot + 1) & (size - 1);
            }
            slots_[slot] = static_cast<std::uint32_t>(i);
        }
    }
    std::vector<std::uint32_t> slots_;
    std::vector<Entry> entries_;
    std::vector<BaseMask> arena_;
};

// windows of one template: positions and lengths that pass the region rule and
// the degeneracy limit, as records
void windows_of(const CandidateTemplate &item,
                const std::vector<BaseMask> &masks, std::uint32_t index,
                const EnumerationOptions &options,
                std::vector<std::vector<Record>> &shards, std::uint64_t &seen) {
    const std::size_t size = masks.size();
    // prefix counts of positions with 2, 3 and 4 variants
    std::vector<std::uint32_t> two(size + 1), three(size + 1), four(size + 1);
    for (std::size_t i = 0; i < size; ++i) {
        const int variants = __builtin_popcount(masks[i]);
        two[i + 1] = two[i] + (variants == 2);
        three[i + 1] = three[i] + (variants == 3);
        four[i + 1] = four[i] + (variants == 4);
    }
    for (std::size_t length = options.min_length; length <= options.max_length;
         ++length) {
        if (length > size) {
            break;
        }
        std::size_t first = 0;
        std::size_t last = size - length; // last start inside the template
        if (options.rule == RegionRule::within) {
            first = item.region.begin;
            if (item.region.end < length || item.region.end - length < first) {
                continue;
            }
            last = std::min(last, item.region.end - length);
        } else if (options.rule == RegionRule::overlap) {
            // the window [start, start + length) shares a base with the region
            if (item.region.end <= item.region.begin) {
                continue;
            }
            first = item.region.begin >= length ? item.region.begin - length + 1
                                                : 0;
            last = std::min(last, item.region.end - 1);
        }
        for (std::size_t start = first; start <= last; ++start) {
            const std::uint64_t degeneracy = [&] {
                std::uint64_t d = 1;
                const auto limit = options.max_degeneracy;
                auto times = [&](std::uint64_t factor, std::uint32_t count) {
                    for (std::uint32_t k = 0; k < count && d <= limit; ++k) {
                        d *= factor;
                    }
                };
                times(2, two[start + length] - two[start]);
                times(3, three[start + length] - three[start]);
                times(4, four[start + length] - four[start]);
                return d;
            }();
            ++seen;
            if (degeneracy > options.max_degeneracy) {
                continue;
            }
            const std::uint64_t hash = hash_masks(masks.data() + start, length);
            shards[hash % shard_count].push_back(
                {hash, index, static_cast<std::uint32_t>(start),
                 static_cast<std::uint32_t>(length)});
        }
    }
}

bool within(const PropertyRange &range, double value) {
    return value >= range.min && value <= range.max;
}

} // namespace

std::string CandidateSet::sequence(std::size_t i) const {
    std::string result;
    result.reserve(length(i));
    for (std::size_t k = 0; k < length(i); ++k) {
        result.push_back(base_symbol(masks(i)[k]));
    }
    return result;
}

CandidateSet
enumerate_candidates(const std::vector<CandidateTemplate> &templates,
                     const EnumerationOptions &options, ThreadPool &pool,
                     const Control &control) {
    if (options.min_length == 0 || options.max_length > max_primer_length ||
        options.min_length > options.max_length) {
        throw std::invalid_argument("primer lengths must be from 1 to " +
                                    std::to_string(max_primer_length) +
                                    ", smallest first");
    }
    if (options.block_templates == 0) {
        throw std::invalid_argument("block_templates must be positive");
    }
    std::vector<Shard> shards(shard_count);
    const unsigned workers = pool.size();
    std::uint64_t windows = 0;
    // per worker, per shard: the records of the current block
    std::vector<std::vector<std::vector<Record>>> buffers(
        workers, std::vector<std::vector<Record>>(shard_count));
    std::vector<std::uint64_t> seen(workers, 0);

    for (std::size_t block = 0; block < templates.size();
         block += options.block_templates) {
        const std::size_t count =
            std::min(options.block_templates, templates.size() - block);
        std::vector<std::vector<BaseMask>> masks(count);
        pool.parallel_for(
            count, 4,
            [&](const Chunk &part) {
                for (std::size_t i = part.begin; i < part.end; ++i) {
                    const auto &item = templates[block + i];
                    masks[i] =
                        base_masks(item.sequence,
                                   "template " + std::to_string(block + i + 1));
                    windows_of(item, masks[i],
                               static_cast<std::uint32_t>(block + i), options,
                               buffers[part.worker], seen[part.worker]);
                }
            },
            control);
        // every shard takes its records of all workers in the order of origin
        pool.parallel_for(
            shard_count, 1,
            [&](const Chunk &part) {
                for (std::size_t s = part.begin; s < part.end; ++s) {
                    std::vector<Record> records;
                    for (unsigned w = 0; w < workers; ++w) {
                        auto &buffer = buffers[w][s];
                        records.insert(records.end(), buffer.begin(),
                                       buffer.end());
                        buffer.clear();
                    }
                    std::sort(records.begin(), records.end(), before);
                    for (const Record &record : records) {
                        const auto &sequence =
                            masks[record.template_index - block];
                        shards[s].insert(record,
                                         sequence.data() + record.position);
                    }
                }
            },
            control);
    }
    for (const auto n : seen) {
        windows += n;
    }

    // the distinct candidates in the order of their origin
    struct Reference {
        std::uint32_t shard;
        std::uint32_t entry;
    };
    std::vector<Reference> order;
    for (std::size_t s = 0; s < shard_count; ++s) {
        for (std::size_t e = 0; e < shards[s].entries().size(); ++e) {
            order.push_back(
                {static_cast<std::uint32_t>(s), static_cast<std::uint32_t>(e)});
        }
    }
    const auto entry_of = [&](const Reference &r) -> const Entry & {
        return shards[r.shard].entries()[r.entry];
    };
    std::sort(order.begin(), order.end(),
              [&](const Reference &a, const Reference &b) {
                  const Entry &x = entry_of(a);
                  const Entry &y = entry_of(b);
                  if (x.first_template != y.first_template) {
                      return x.first_template < y.first_template;
                  }
                  if (x.first_position != y.first_position) {
                      return x.first_position < y.first_position;
                  }
                  return x.length < y.length;
              });

    // cheap limits, once per distinct candidate
    std::vector<char> keep(order.size(), 1);
    const CandidateLimits &limits = options.limits;
    const bool limited =
        !limits.gc_ratio.unlimited() || !limits.gc_clamp.unlimited() ||
        !limits.runs.unlimited() || !limits.repeats.unlimited();
    if (limited) {
        pool.parallel_for(
            order.size(), 2048,
            [&](const Chunk &part) {
                std::string text;
                for (std::size_t i = part.begin; i < part.end; ++i) {
                    const Entry &entry = entry_of(order[i]);
                    const BaseMask *masks = shards[order[i].shard].masks(entry);
                    text.clear();
                    for (std::size_t k = 0; k < entry.length; ++k) {
                        text.push_back(base_symbol(masks[k]));
                    }
                    const StringProperties p = string_properties(text, text);
                    keep[i] =
                        within(limits.gc_ratio, p.gc_ratio) &&
                        within(limits.gc_clamp,
                               static_cast<double>(p.gc_clamp)) &&
                        within(limits.runs, static_cast<double>(p.runs)) &&
                        within(limits.repeats, static_cast<double>(p.repeats));
                }
            },
            control);
    }

    CandidateSet result;
    result.windows_ = windows;
    result.distinct_ = order.size();
    for (std::size_t i = 0; i < order.size(); ++i) {
        if (!keep[i]) {
            continue;
        }
        const Entry &entry = entry_of(order[i]);
        const BaseMask *masks = shards[order[i].shard].masks(entry);
        result.masks_.insert(result.masks_.end(), masks, masks + entry.length);
        result.begin_.push_back(result.masks_.size());
        result.first_template_.push_back(entry.first_template);
        result.first_position_.push_back(entry.first_position);
        result.template_count_.push_back(entry.count);
    }
    return result;
}

} // namespace openprimer
