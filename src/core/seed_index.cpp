#include "core/seed_index.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <tuple>

#if defined(__GNUC__) && defined(__x86_64__)
#define OPENPRIMER_SEED_BMI2
#define OPENPRIMER_SEED_INLINE __attribute__((always_inline)) inline
#else
#define OPENPRIMER_SEED_INLINE inline
#endif

namespace openprimer {

namespace {

bool has_bmi2() noexcept {
#ifdef OPENPRIMER_SEED_BMI2
    return __builtin_cpu_supports("bmi2") != 0 &&
           __builtin_cpu_supports("popcnt") != 0;
#else
    return false;
#endif
}

// more variants than this and a block of a primer is not looked up
constexpr std::size_t max_primer_variants = 64;
// more keys than this and a template position goes to the list for every lookup
constexpr std::size_t max_template_variants = 16;

std::size_t table_size(std::size_t key_length) {
    return std::size_t{1} << (2 * key_length);
}

// calls use(key) for every sequence of bases that the codes can read
template <class Use>
void for_each_key(const BaseMask *codes, std::size_t length, Use use,
                  std::uint32_t prefix = 0) {
    if (length == 0) {
        use(prefix);
        return;
    }
    for (unsigned bases = *codes; bases != 0; bases &= bases - 1) {
        const auto base = static_cast<std::uint32_t>(std::countr_zero(bases));
        for_each_key(codes + 1, length - 1, use, (prefix << 2U) | base);
    }
}

std::size_t variants(const BaseMask *codes, std::size_t length,
                     std::size_t limit) {
    std::size_t result = 1;
    for (std::size_t i = 0; i < length && result <= limit; ++i) {
        result *= static_cast<std::size_t>(
            std::popcount(static_cast<unsigned>(codes[i])));
    }
    return result;
}

// the positions of a template that a table of keys has to cover
Region covered(const Template &target, std::size_t max_length,
               RegionRule rule) {
    const Region allowed = target.allowed();
    switch (rule) {
    case RegionRule::within:
        return allowed;
    case RegionRule::overlap:
        if (allowed.begin == allowed.end) {
            return {};
        }
        return {allowed.begin - std::min(allowed.begin, max_length),
                std::min(target.length(), allowed.end + max_length)};
    case RegionRule::ignore:
        break;
    }
    return {0, target.length()};
}

// Calls keyed(position, key) or always(position) for every position of the
// template at which a block can be found, in the order of the positions.
template <class Keyed, class Always>
void for_each_window(const Template &target, std::size_t key_length,
                     Region range, std::size_t max_n,
                     std::vector<BaseMask> &codes, Keyed keyed, Always always) {
    if (range.end - range.begin < key_length) {
        return;
    }
    codes.resize(range.end - range.begin);
    for (std::size_t at = 0; at < codes.size(); at += word_bits) {
        std::array<std::uint64_t, base_count> planes{};
        for (std::size_t base = 0; base < base_count; ++base) {
            planes[base] = target.window(base, range.begin + at);
        }
        const std::size_t count = std::min(codes.size() - at, word_bits);
        for (std::size_t i = 0; i < count; ++i) {
            unsigned mask = 0;
            for (std::size_t base = 0; base < base_count; ++base) {
                mask |= static_cast<unsigned>((planes[base] >> i) & 1U) << base;
            }
            codes[at + i] = static_cast<BaseMask>(mask);
        }
    }
    const auto low = static_cast<std::uint32_t>(table_size(key_length) - 1);
    std::uint32_t key = 0;     // of the plain bases seen last
    std::size_t plain_run = 0; // how many of them
    for (std::size_t i = 0; i < codes.size(); ++i) {
        const auto mask = static_cast<unsigned>(codes[i]);
        if (std::has_single_bit(mask)) {
            key = ((key << 2U) |
                   static_cast<std::uint32_t>(std::countr_zero(mask))) &
                  low;
            ++plain_run;
        } else {
            plain_run = 0;
        }
        if (i + 1 < key_length) {
            continue;
        }
        const std::size_t from = i + 1 - key_length;
        const auto position = range.begin + from;
        if (plain_run >= key_length) {
            keyed(position, key);
            continue;
        }
        // a window with too many N is part of no site
        if (static_cast<std::size_t>(target.n_count(position, key_length)) >
            max_n) {
            continue;
        }
        const BaseMask *window = codes.data() + from;
        if (variants(window, key_length, max_template_variants) >
            max_template_variants) {
            always(position);
        } else {
            for_each_key(window, key_length, [&](std::uint32_t variant) {
                keyed(position, variant);
            });
        }
    }
}

} // namespace

SeedPlan plan_seeds(const Primer &primer, const SearchRules &rules) {
    const std::size_t length = primer.length();
    if (rules.max_mismatches >= length) {
        return {};
    }
    const std::size_t count = rules.max_mismatches + 1;
    std::array<BaseMask, max_primer_length> codes{};
    for (std::size_t i = 0; i < length; ++i) {
        codes[i] = primer.at(i);
    }
    SeedPlan plan;
    plan.blocks.resize(count);
    for (std::size_t b = 0; b < count; ++b) {
        const std::size_t from = b * length / count;
        const std::size_t to = (b + 1) * length / count;
        const std::size_t key_length = std::min(to - from, max_key_length);
        const BaseMask *block_codes = codes.data() + from;
        const std::size_t keys =
            variants(block_codes, key_length, max_primer_variants);
        if (keys > max_primer_variants) {
            return {};
        }
        SeedPlan::Block &block = plan.blocks[b];
        block.offset = static_cast<std::uint8_t>(from);
        block.length = static_cast<std::uint8_t>(key_length);
        block.positions = ((std::uint64_t{1} << key_length) - 1) << from;
        block.keys.reserve(keys);
        for_each_key(block_codes, key_length,
                     [&](std::uint32_t key) { block.keys.push_back(key); });
        plan.load += static_cast<double>(keys) /
                     static_cast<double>(table_size(key_length));
    }
    return plan;
}

SeedIndex::SeedIndex(const TemplateSet &templates,
                     std::span<const SeedPlan> plans, std::size_t max_length,
                     const SearchRules &rules, ThreadPool &pool,
                     const Control &control)
    : templates_(templates), rules_(rules) {
    // a table entry per address and variant has to be countable
    if (templates.words() > std::numeric_limits<std::uint32_t>::max() /
                                (word_bits * max_template_variants)) {
        throw InvalidSequence("the templates are too long for the index");
    }
    for (std::size_t base = 0; base < base_count; ++base) {
        planes_[base] = templates.plane(static_cast<BaseMask>(1U << base));
    }
    owner_.resize(templates.words());
    for (std::size_t t = 0; t < templates.size(); ++t) {
        const std::size_t first = templates.address(t) / word_bits;
        const std::size_t count = (templates[t].length() / word_bits) + 2;
        std::fill_n(owner_.begin() + static_cast<std::ptrdiff_t>(first), count,
                    static_cast<std::uint32_t>(t));
    }
    std::array<bool, max_key_length + 1> wanted{};
    for (const SeedPlan &plan : plans) {
        for (const SeedPlan::Block &block : plan.blocks) {
            wanted.at(block.length) = true;
        }
    }
    for (std::size_t length = 1; length <= max_key_length; ++length) {
        if (wanted[length]) {
            build(length, max_length, pool, control);
        }
    }
}

// A counting sort in two passes over segments of the templates. The segments do
// not depend on the number of threads and their results are put one after the
// other, so every list is in the order of the positions.
void SeedIndex::build(std::size_t key_length, std::size_t max_length,
                      ThreadPool &pool, const Control &control) {
    constexpr std::size_t segment_count = 32;
    const std::size_t per_segment =
        (templates_.size() + segment_count - 1) / segment_count;
    struct Segment {
        std::vector<std::uint32_t> counts; // per key; then where to write
        std::vector<std::uint32_t> always;
    };
    std::vector<Segment> segments(segment_count);
    const std::size_t keys = table_size(key_length);

    // for every window of a segment's templates
    const auto walk = [&](std::size_t number, const StopSignal &stop,
                          auto keyed, auto always) {
        std::vector<BaseMask> codes;
        const std::size_t begin =
            std::min(number * per_segment, templates_.size());
        const std::size_t end =
            std::min(begin + per_segment, templates_.size());
        for (std::size_t t = begin; t < end && !stop.requested(); ++t) {
            const Template &target = templates_[t];
            const std::size_t base = templates_.address(t);
            for_each_window(
                target, key_length, covered(target, max_length, rules_.region),
                rules_.max_template_n, codes,
                [&](std::size_t position, std::uint32_t key) {
                    keyed(static_cast<std::uint32_t>(base + position), key);
                },
                [&](std::size_t position) {
                    always(static_cast<std::uint32_t>(base + position));
                });
        }
    };

    pool.parallel_for(
        segment_count, 1,
        [&](const Chunk &part) {
            for (std::size_t s = part.begin; s < part.end; ++s) {
                Segment &segment = segments[s];
                segment.counts.assign(keys, 0);
                walk(
                    s, part.stop,
                    [&](std::uint32_t, std::uint32_t key) {
                        ++segment.counts[key];
                    },
                    [&](std::uint32_t position) {
                        segment.always.push_back(position);
                    });
            }
        },
        control);

    Table &table = tables_.at(key_length);
    table.first.assign(keys + 1, 0);
    std::uint32_t total = 0;
    for (std::size_t key = 0; key < keys; ++key) {
        table.first[key] = total;
        for (Segment &segment : segments) {
            const std::uint32_t count = segment.counts[key];
            segment.counts[key] = total;
            total += count;
        }
    }
    table.first[keys] = total;
    table.places.resize(total);
    table.in_always.assign(templates_.words(), 0);
    for (const Segment &segment : segments) {
        for (const std::uint32_t position : segment.always) {
            table.always.push_back(position);
            table.in_always[position / word_bits] |= std::uint64_t{1}
                                                     << (position % word_bits);
        }
    }

    pool.parallel_for(
        segment_count, 1,
        [&](const Chunk &part) {
            for (std::size_t s = part.begin; s < part.end; ++s) {
                std::vector<std::uint32_t> &next = segments[s].counts;
                walk(
                    s, part.stop,
                    [&](std::uint32_t position, std::uint32_t key) {
                        table.places[next[key]++] = position;
                    },
                    [](std::uint32_t) {});
            }
        },
        control);
}

void SeedIndex::find(const Primer &primer, const SeedPlan &plan,
                     std::uint32_t primer_index, std::vector<Match> &matches,
                     bool portable) const {
    matches.clear();
    Sought sought{primer,
                  {},
                  ~std::uint64_t{0} >> (word_bits - primer.length()),
                  required_positions(rules_.required_3prime, primer.length())};
    for (std::size_t base = 0; base < base_count; ++base) {
        sought.planes[base] = primer.plane(base);
    }
    static const bool bmi2 = has_bmi2();
    if (bmi2 && !portable) {
        look_up_bmi2(sought, plan, primer_index, matches);
    } else {
        look_up(sought, plan, primer_index, matches);
    }
    std::sort(matches.begin(), matches.end(),
              [](const Match &a, const Match &b) {
                  return std::tie(a.template_index, a.start) <
                         std::tie(b.template_index, b.start);
              });
}

OPENPRIMER_SEED_INLINE void
SeedIndex::look_up(const Sought &sought, const SeedPlan &plan,
                   std::uint32_t primer_index,
                   std::vector<Match> &matches) const {
    for (std::size_t b = 0; b < plan.blocks.size(); ++b) {
        const SeedPlan::Block &block = plan.blocks[b];
        const Table &table = tables_.at(block.length);
        for (const std::uint32_t key : block.keys) {
            for (std::uint32_t n = table.first[key]; n < table.first[key + 1];
                 ++n) {
                verify(sought, plan, b, key, table.places[n], primer_index,
                       matches);
            }
        }
        for (const std::uint32_t position : table.always) {
            verify(sought, plan, b, -1, position, primer_index, matches);
        }
    }
}

#ifdef OPENPRIMER_SEED_BMI2
__attribute__((target("bmi2,popcnt"), flatten))
#endif
void SeedIndex::look_up_bmi2(const Sought &sought, const SeedPlan &plan,
                             std::uint32_t primer_index,
                             std::vector<Match> &matches) const {
    look_up(sought, plan, primer_index, matches);
}

// Adds the site that has block `block_number` of the primer at `position`, if
// it is a match and this lookup is the one that reports it. `key` is the key
// looked up, or negative for the list that every lookup goes through.
OPENPRIMER_SEED_INLINE void
SeedIndex::verify(const Sought &sought, const SeedPlan &plan,
                  std::size_t block_number, std::int64_t key,
                  std::uint32_t address, std::uint32_t primer_index,
                  std::vector<Match> &matches) const {
    const SeedPlan::Block &block = plan.blocks[block_number];
    if (address < block.offset) {
        return;
    }
    // Most places fail on their mismatches, so those come first, before the
    // template is even known. A site that starts before its template is read
    // from the one before and rejected afterwards.
    const std::size_t site = address - block.offset;
    std::uint64_t matched = 0;
    for (std::size_t base = 0; base < base_count; ++base) {
        matched |= plane_window(planes_[base], site) & sought.planes[base];
    }
    const std::uint64_t mismatches = ~matched & sought.positions;
    // Dropping one mismatch per allowed one leaves nothing, or the site fails.
    // Without a population count instruction this is the faster test.
    std::uint64_t excess = mismatches;
    for (std::size_t n = 0; n < rules_.max_mismatches; ++n) {
        excess &= excess - 1;
    }
    if (excess != 0 || (mismatches & sought.required) != 0) {
        return;
    }
    const std::uint32_t index = owner_[address / word_bits];
    const std::size_t local = address - templates_.address(index);
    if (local < block.offset) {
        return;
    }
    const Primer &primer = sought.primer;
    const Template &target = templates_[index];
    const std::size_t start = local - block.offset;
    const Region range = start_range(target.length(), target.allowed(),
                                     primer.length(), rules_.region);
    if (start < range.begin || start >= range.end) {
        return;
    }
    // the first block that comes across a site reports it
    for (std::size_t j = 0; j < block_number; ++j) {
        const SeedPlan::Block &earlier = plan.blocks[j];
        if ((mismatches & earlier.positions) == 0) {
            return;
        }
        const std::size_t other = site + earlier.offset;
        const Table &table = tables_.at(earlier.length);
        if (((table.in_always[other / word_bits] >> (other % word_bits)) &
             1U) != 0) {
            return;
        }
    }
    // and of its keys, the one made of the first base that fits everywhere
    if (key >= 0 && block.keys.size() > 1) {
        std::int64_t first = 0;
        for (std::size_t i = 0; i < block.length; ++i) {
            const auto shared = static_cast<unsigned>(
                primer.at(block.offset + i) & target.at(local + i));
            first = (first << 2) | std::countr_zero(shared);
        }
        if (first != key) {
            return;
        }
    }
    if (static_cast<std::size_t>(target.n_count(start, primer.length())) >
        rules_.max_template_n) {
        return;
    }
    matches.push_back(
        {primer_index, index, static_cast<std::uint32_t>(start), mismatches});
}

} // namespace openprimer
