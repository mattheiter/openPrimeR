#include "core/seed_index.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>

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
// A position put into a table costs about as much as verifying this many
// places, and a table costs as much as these many even over few positions.
// Fitted to where pairs of blocks started to pay on antibody regions (ticket
// E3-06).
constexpr double build_cost = 2;
constexpr double table_cost = 200'000;
// The tables are built side by side, each in segments of the templates. All
// tables together are cut into about this many.
constexpr std::size_t build_segments = 96;
// the further tables for pairs of blocks may take this much memory
constexpr std::size_t max_paired_bytes = std::size_t{512} << 20U;
constexpr std::size_t shape_codes =
    (max_key_length + 1) * (max_key_length + 1) * word_bits;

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

// the plain bases seen last, as a key
struct Rolling {
    std::uint32_t key = 0;
    std::uint32_t low = 0;     // the bits of a whole key
    std::size_t plain_run = 0; // how many plain bases in a row
    std::size_t length = 0;
    void push(BaseMask code) noexcept {
        const auto mask = static_cast<unsigned>(code);
        if (std::has_single_bit(mask)) {
            key = ((key << 2U) |
                   static_cast<std::uint32_t>(std::countr_zero(mask))) &
                  low;
            ++plain_run;
        } else {
            plain_run = 0;
        }
    }
    [[nodiscard]] bool complete() const noexcept { return plain_run >= length; }
};

Rolling rolling(std::size_t length) noexcept {
    return {0, static_cast<std::uint32_t>(table_size(length) - 1), 0, length};
}

// Calls keyed(position, key) or always(position) for every position of the
// template at which a window of the shape can be part of a site, in the order
// of the positions.
template <class Keyed, class Always>
void for_each_window(const Template &target, KeyShape shape, Region range,
                     std::size_t max_n, std::vector<BaseMask> &codes,
                     Keyed keyed, Always always) {
    const std::size_t span = shape.span();
    if (range.end - range.begin < span) {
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
    const bool paired = shape.second != 0;
    Rolling head = rolling(shape.first);
    Rolling tail = rolling(shape.second);
    for (std::size_t i = 0; i + 1 < shape.first; ++i) {
        head.push(codes[i]);
    }
    for (std::size_t i = shape.gap; i + 1 < span && paired; ++i) {
        tail.push(codes[i]);
    }
    std::array<BaseMask, max_key_length> window{};
    for (std::size_t from = 0; from + span <= codes.size(); ++from) {
        head.push(codes[from + shape.first - 1]);
        if (paired) {
            tail.push(codes[from + span - 1]);
        }
        const auto position = range.begin + from;
        if (head.complete() && (!paired || tail.complete())) {
            keyed(position, (head.key << (2U * shape.second)) | tail.key);
            continue;
        }
        // a window with too many N is part of no site
        if (static_cast<std::size_t>(target.n_count(position, span)) > max_n) {
            continue;
        }
        const BaseMask *read = codes.data() + from;
        std::copy_n(read, shape.first, window.begin());
        std::copy_n(read + shape.gap, shape.second,
                    window.begin() + shape.first);
        if (variants(window.data(), shape.length(), max_template_variants) >
            max_template_variants) {
            always(position);
        } else {
            for_each_key(
                window.data(), shape.length(),
                [&](std::uint32_t variant) { keyed(position, variant); });
        }
    }
}

// the codes of a primer's window, one after the other; returns how many keys
// they can read, or more than max_primer_variants
std::size_t read_window(const Primer &primer, const SeedLookup &lookup,
                        std::array<BaseMask, max_key_length> &window) {
    const KeyShape shape = lookup.shape;
    // a shape never has more bases than a key: the limits say so to the
    // compiler as well
    const std::size_t first =
        std::min<std::size_t>(shape.first, max_key_length);
    const std::size_t second =
        std::min<std::size_t>(shape.second, max_key_length - first);
    for (std::size_t i = 0; i < first; ++i) {
        window[i] = primer.at(lookup.offset + i);
    }
    for (std::size_t i = 0; i < second; ++i) {
        window[first + i] = primer.at(lookup.offset + shape.gap + i);
    }
    return variants(window.data(), shape.length(), max_primer_variants);
}

// calls use(offset, shape) for the keys of a primer in turn
template <class Use>
void for_each_lookup(std::size_t length, std::size_t max_mismatches,
                     std::size_t exact, Use use) {
    const std::size_t count = max_mismatches + exact;
    const auto start = [&](std::size_t b) { return b * length / count; };
    const auto size = [&](std::size_t b) { return start(b + 1) - start(b); };
    for (std::size_t i = 0; i < count; ++i) {
        if (exact == 1) {
            use(start(i), KeyShape{static_cast<std::uint8_t>(
                                       std::min(size(i), max_key_length)),
                                   0, 0});
            continue;
        }
        for (std::size_t j = i + 1; j < count; ++j) {
            // half a key from the first block, the rest from the second
            const std::size_t first = std::min(size(i), max_key_length / 2);
            use(start(i),
                KeyShape{static_cast<std::uint8_t>(first),
                         static_cast<std::uint8_t>(start(j) - start(i)),
                         static_cast<std::uint8_t>(
                             std::min(size(j), max_key_length - first))});
        }
    }
}

SeedLookup make_lookup(std::size_t offset, KeyShape shape) {
    std::uint64_t positions = ((std::uint64_t{1} << shape.first) - 1) << offset;
    if (shape.second != 0) {
        positions |= ((std::uint64_t{1} << shape.second) - 1)
                     << (offset + shape.gap);
    }
    return {static_cast<std::uint8_t>(offset), shape, positions};
}

} // namespace

Repeats find_repeats(const TemplateSet &templates, const SearchRules &rules) {
    if (rules.region != RegionRule::within) {
        return {};
    }
    Repeats result;
    std::unordered_map<std::string, std::uint32_t> first;
    first.reserve(templates.size());
    std::string codes;
    for (std::size_t t = 0; t < templates.size(); ++t) {
        const Region allowed = templates[t].allowed();
        codes.clear();
        for (std::size_t i = allowed.begin; i < allowed.end; ++i) {
            codes.push_back(static_cast<char>(templates[t].at(i)));
        }
        const auto [found, added] =
            first.try_emplace(codes, static_cast<std::uint32_t>(t));
        if (added) {
            continue;
        }
        if (!result.any()) {
            result.copies.resize(templates.size());
            result.repeated.assign(templates.size(), 0);
        }
        result.copies[found->second].push_back(static_cast<std::uint32_t>(t));
        result.repeated[t] = 1;
    }
    return result;
}

SeedLayout seed_layout(std::size_t length, std::size_t max_mismatches,
                       std::size_t exact) {
    SeedLayout layout;
    for_each_lookup(
        length, max_mismatches, exact, [&](std::size_t offset, KeyShape shape) {
            layout.lookups.at(layout.size++) = make_lookup(offset, shape);
        });
    return layout;
}

SeedPlan plan_seeds(const Primer &primer, const SearchRules &rules,
                    std::size_t exact) {
    const std::size_t length = primer.length();
    if (rules.max_mismatches >= length || exact < 1 || exact > 2 ||
        (exact == 2 && rules.max_mismatches > max_paired_mismatches) ||
        rules.max_mismatches + exact > length) {
        return {};
    }
    double load = 0;
    std::size_t lookups = 0;
    bool usable = true;
    for_each_lookup(length, rules.max_mismatches, exact,
                    [&](std::size_t offset, KeyShape shape) {
                        std::array<BaseMask, max_key_length> window{};
                        const std::size_t keys = read_window(
                            primer, make_lookup(offset, shape), window);
                        usable = usable && keys <= max_primer_variants;
                        load += static_cast<double>(keys) /
                                static_cast<double>(table_size(shape.length()));
                        ++lookups;
                    });
    if (!usable) {
        return {};
    }
    return {load, static_cast<std::uint8_t>(length),
            static_cast<std::uint8_t>(exact),
            static_cast<std::uint8_t>(lookups)};
}

void pair_blocks(std::span<const Primer> primers,
                 std::span<const std::uint32_t> indexed,
                 const TemplateSet &templates, const Repeats &repeats,
                 std::size_t max_length, const SearchRules &rules,
                 std::span<SeedPlan> plans, ThreadPool &pool,
                 const Control &control) {
    std::vector<SeedPlan> paired(indexed.size());
    pool.parallel_for(
        indexed.size(), 1024,
        [&](const Chunk &part) {
            for (std::size_t n = part.begin; n < part.end; ++n) {
                paired[n] = plan_seeds(primers[indexed[n]], rules, 2);
            }
        },
        control);
    // most of a primer's load has to go for the further lookups to be worth it
    const auto worth = [&](std::size_t n) {
        return paired[n].usable() &&
               paired[n].load <= plans[indexed[n]].load / 2;
    };
    // primers of one length share their shapes
    std::array<bool, max_primer_length + 1> counted{};
    std::vector<bool> shapes(shape_codes);
    std::size_t tables = 0;
    double saved = 0; // places not verified, per position of the templates
    for (std::size_t n = 0; n < indexed.size(); ++n) {
        if (!worth(n)) {
            continue;
        }
        const SeedPlan &plan = paired[n];
        saved += plans[indexed[n]].load - plan.load;
        if (!counted.at(plan.length)) {
            counted.at(plan.length) = true;
            for_each_lookup(plan.length, rules.max_mismatches, 2,
                            [&](std::size_t, KeyShape shape) {
                                if (!shapes[shape.code()]) {
                                    shapes[shape.code()] = true;
                                    ++tables;
                                }
                            });
        }
    }
    std::size_t positions = 0;
    for (std::size_t t = 0; t < templates.size(); ++t) {
        if (repeats.skipped(t)) {
            continue;
        }
        const Region range = covered(templates[t], max_length, rules.region);
        positions += range.end - range.begin;
    }
    const double verified = saved * static_cast<double>(positions);
    const double built =
        static_cast<double>(tables) *
        ((build_cost * static_cast<double>(positions)) + table_cost);
    if (tables == 0 || verified <= built ||
        positions > max_paired_bytes / sizeof(std::uint32_t) / tables) {
        return;
    }
    for (std::size_t n = 0; n < indexed.size(); ++n) {
        if (worth(n)) {
            plans[indexed[n]] = paired[n];
        }
    }
}

SeedIndex::SeedIndex(const TemplateSet &templates,
                     std::span<const SeedPlan> plans, std::size_t max_length,
                     const SearchRules &rules, ThreadPool &pool,
                     const Control &control, const Repeats *repeats)
    : templates_(templates), repeats_(repeats), rules_(rules) {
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
    numbers_.assign(shape_codes, std::numeric_limits<std::uint16_t>::max());
    std::vector<KeyShape> shapes;
    std::array<std::array<bool, max_primer_length + 1>, 3> seen{};
    for (const SeedPlan &plan : plans) {
        if (!plan.usable() || seen.at(plan.exact).at(plan.length)) {
            continue;
        }
        seen.at(plan.exact).at(plan.length) = true;
        planned_ = seen;
        for_each_lookup(
            plan.length, rules.max_mismatches, plan.exact,
            [&](std::size_t, KeyShape shape) {
                std::uint16_t &number = numbers_[shape.code()];
                if (number == std::numeric_limits<std::uint16_t>::max()) {
                    number = static_cast<std::uint16_t>(shapes.size());
                    shapes.push_back(shape);
                }
            });
    }
    tables_.resize(shapes.size());
    build(shapes, max_length, pool, control);
}

// A counting sort in two passes over segments of the templates. The segments do
// not depend on the number of threads and their results are put one after the
// other, so every list is in the order of the positions.
void SeedIndex::build(std::span<const KeyShape> shapes, std::size_t max_length,
                      ThreadPool &pool, const Control &control) {
    struct Segment {
        std::size_t table;
        std::size_t begin; // templates
        std::size_t end;
        std::vector<std::uint32_t> counts; // per key; then where to write
        std::vector<std::uint32_t> always;
    };
    std::vector<Segment> segments;
    std::vector<std::size_t> first_segment{0}; // of each table
    const std::size_t most = std::max<std::size_t>(
        build_segments / std::max<std::size_t>(shapes.size(), 1), 1);
    for (std::size_t n = 0; n < shapes.size(); ++n) {
        // fewer where there are not many positions for each key to count
        const std::size_t count = std::clamp<std::size_t>(
            templates_.words() * word_bits / table_size(shapes[n].length()), 1,
            most);
        const std::size_t each = (templates_.size() + count - 1) / count;
        for (std::size_t s = 0; s < count; ++s) {
            segments.push_back({n,
                                std::min(s * each, templates_.size()),
                                std::min((s + 1) * each, templates_.size()),
                                {},
                                {}});
        }
        first_segment.push_back(segments.size());
    }

    // for every window of a segment's templates
    const auto walk = [&](const Segment &segment, const StopSignal &stop,
                          auto keyed, auto always) {
        std::vector<BaseMask> codes;
        for (std::size_t t = segment.begin;
             t < segment.end && !stop.requested(); ++t) {
            if (repeats_ != nullptr && repeats_->skipped(t)) {
                continue;
            }
            const Template &target = templates_[t];
            const std::size_t base = templates_.address(t);
            for_each_window(
                target, shapes[segment.table],
                covered(target, max_length, rules_.region),
                rules_.max_template_n, codes,
                [&](std::size_t position, std::uint32_t key) {
                    keyed(static_cast<std::uint32_t>(base + position), key);
                },
                [&](std::size_t position) {
                    always(static_cast<std::uint32_t>(base + position));
                });
        }
    };
    // runs body for each of `count` items, one at a time
    const auto for_each = [&](std::size_t count, auto body) {
        pool.parallel_for(
            count, 1,
            [&](const Chunk &part) {
                for (std::size_t i = part.begin; i < part.end; ++i) {
                    body(i, part.stop);
                }
            },
            control);
    };

    for_each(segments.size(), [&](std::size_t s, const StopSignal &stop) {
        Segment &segment = segments[s];
        segment.counts.assign(table_size(shapes[segment.table].length()), 0);
        walk(
            segment, stop,
            [&](std::uint32_t, std::uint32_t key) { ++segment.counts[key]; },
            [&](std::uint32_t position) {
                segment.always.push_back(position);
            });
    });

    for_each(shapes.size(), [&](std::size_t n, const StopSignal &) {
        Table &table = tables_[n];
        const std::size_t keys = table_size(shapes[n].length());
        const auto own = std::span(segments).subspan(
            first_segment[n], first_segment[n + 1] - first_segment[n]);
        table.first.assign(keys + 1, 0);
        std::uint32_t total = 0;
        for (std::size_t key = 0; key < keys; ++key) {
            table.first[key] = total;
            for (Segment &segment : own) {
                const std::uint32_t count = segment.counts[key];
                segment.counts[key] = total;
                total += count;
            }
        }
        table.first[keys] = total;
        table.places.resize(total);
        table.in_always.assign(templates_.words(), 0);
        for (const Segment &segment : own) {
            for (const std::uint32_t position : segment.always) {
                table.always.push_back(position);
                table.in_always[position / word_bits] |=
                    std::uint64_t{1} << (position % word_bits);
            }
        }
    });

    for_each(segments.size(), [&](std::size_t s, const StopSignal &stop) {
        Segment &segment = segments[s];
        Table &table = tables_[segment.table];
        walk(
            segment, stop,
            [&](std::uint32_t position, std::uint32_t key) {
                table.places[segment.counts[key]++] = position;
            },
            [](std::uint32_t) {});
    });
}

void SeedIndex::find(const Primer &primer, const SeedPlan &plan,
                     std::uint32_t primer_index, std::vector<Match> &matches,
                     bool portable) const {
    matches.clear();
    if (!plan.usable() || !planned_.at(plan.exact).at(plan.length)) {
        throw std::invalid_argument(
            "seed index: the plan was not given to the index");
    }
    Sought sought{primer,
                  {},
                  ~std::uint64_t{0} >> (word_bits - primer.length()),
                  required_positions(rules_.required_3prime, primer.length())};
    for (std::size_t base = 0; base < base_count; ++base) {
        sought.planes[base] = primer.plane(base);
    }
    const SeedLayout layout =
        seed_layout(primer.length(), rules_.max_mismatches, plan.exact);
    static const bool bmi2 = has_bmi2();
    if (bmi2 && !portable) {
        look_up_bmi2(sought, layout, primer_index, matches);
    } else {
        look_up(sought, layout, primer_index, matches);
    }
    std::sort(matches.begin(), matches.end(),
              [](const Match &a, const Match &b) {
                  return std::tie(a.template_index, a.start) <
                         std::tie(b.template_index, b.start);
              });
}

OPENPRIMER_SEED_INLINE void
SeedIndex::look_up(const Sought &sought, const SeedLayout &layout,
                   std::uint32_t primer_index,
                   std::vector<Match> &matches) const {
    for (std::size_t n = 0; n < layout.size; ++n) {
        const SeedLookup &lookup = layout.lookups[n];
        const Table &table = table_of(lookup.shape);
        std::array<BaseMask, max_key_length> window{};
        // with one key only, no site can be found under two
        const bool several = read_window(sought.primer, lookup, window) > 1;
        for_each_key(window.data(), lookup.shape.length(),
                     [&](std::uint32_t key) {
                         const std::int64_t told =
                             several ? static_cast<std::int64_t>(key) : -1;
                         for (std::uint32_t at = table.first[key];
                              at < table.first[key + 1]; ++at) {
                             verify(sought, layout, n, told, table.places[at],
                                    primer_index, matches);
                         }
                     });
        for (const std::uint32_t position : table.always) {
            verify(sought, layout, n, -1, position, primer_index, matches);
        }
    }
}

#ifdef OPENPRIMER_SEED_BMI2
__attribute__((target("bmi2,popcnt"), flatten))
#endif
void SeedIndex::look_up_bmi2(const Sought &sought, const SeedLayout &layout,
                             std::uint32_t primer_index,
                             std::vector<Match> &matches) const {
    look_up(sought, layout, primer_index, matches);
}

// Adds the site that has the window of lookup `number` of the primer at
// `address`, if it is a match and this lookup is the one that reports it. `key`
// is the key looked up, or negative for the list that every lookup goes
// through.
OPENPRIMER_SEED_INLINE void
SeedIndex::verify(const Sought &sought, const SeedLayout &layout,
                  std::size_t number, std::int64_t key, std::uint32_t address,
                  std::uint32_t primer_index,
                  std::vector<Match> &matches) const {
    const SeedLookup &lookup = layout.lookups[number];
    if (address < lookup.offset) {
        return;
    }
    // Most places fail on their mismatches, so those come first, before the
    // template is even known. A site that starts before its template is read
    // from the one before and rejected afterwards.
    const std::size_t site = address - lookup.offset;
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
    if (local < lookup.offset) {
        return;
    }
    const Primer &primer = sought.primer;
    const Template &target = templates_[index];
    const std::size_t start = local - lookup.offset;
    const Region range = start_range(target.length(), target.allowed(),
                                     primer.length(), rules_.region);
    if (start < range.begin || start >= range.end) {
        return;
    }
    // the first lookup that comes across a site reports it
    for (std::size_t j = 0; j < number; ++j) {
        const SeedLookup &earlier = layout.lookups[j];
        if ((mismatches & earlier.positions) == 0) {
            return;
        }
        const std::size_t other = site + earlier.offset;
        const Table &table = table_of(earlier.shape);
        if (((table.in_always[other / word_bits] >> (other % word_bits)) &
             1U) != 0) {
            return;
        }
    }
    // and of its keys, the one made of the first base that fits everywhere
    if (key >= 0) {
        std::int64_t first = 0;
        for (std::uint64_t left = lookup.positions; left != 0;
             left &= left - 1) {
            const auto i = static_cast<std::size_t>(std::countr_zero(left));
            const auto shared =
                static_cast<unsigned>(primer.at(i) & target.at(start + i));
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
