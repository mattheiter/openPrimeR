#include "core/scan.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <limits>
#include <tuple>

namespace openprimer {

namespace {

// a primer as the kernel reads it
struct Pattern {
    std::array<BaseMask, max_primer_length> code{};
    // the positions that must match, then those whose mismatches are counted
    std::array<std::uint8_t, max_primer_length> order{};
    std::size_t length = 0;
    std::size_t required = 0;
    std::size_t limit = 0; // mismatches, no more than the length
};

Pattern prepare(const Primer &primer, const SearchRules &rules) {
    Pattern result;
    result.length = primer.length();
    result.limit = std::min(rules.max_mismatches, result.length);
    const std::uint64_t must =
        required_positions(rules.required_3prime, result.length);
    std::size_t next = 0;
    for (const unsigned wanted : {1U, 0U}) {
        // from the 3' end, where the required positions usually are
        for (std::size_t i = result.length; i-- > 0;) {
            if (((must >> i) & 1U) == wanted) {
                result.order[next++] = static_cast<std::uint8_t>(i);
            }
        }
    }
    result.required = static_cast<std::size_t>(std::popcount(must));
    for (std::size_t i = 0; i < result.length; ++i) {
        result.code[i] = primer.at(i);
    }
    return result;
}

// 64 bits of a plane from `position` on
inline std::uint64_t window(const std::uint64_t *plane, std::size_t position) {
    const std::size_t word = position / word_bits;
    const std::size_t shift = position % word_bits;
    return (plane[word] >> shift) |
           ((plane[word + 1] << 1U) << (word_bits - 1 - shift));
}

using Planes = std::array<const std::uint64_t *, max_primer_length>;

// The starts first + b, for the bits b of `candidates`, at which the primer
// meets the position and mismatch rules. A counter of `Bits` bits per start is
// preset so that it overflows with the first mismatch beyond the limit.
template <unsigned Bits>
std::uint64_t matching_starts(const Pattern &pattern, const Planes &planes,
                              std::size_t first, std::uint64_t candidates) {
    for (std::size_t n = 0; n < pattern.required; ++n) {
        const std::size_t i = pattern.order[n];
        candidates &= window(planes[i], first + i);
    }
    if (candidates == 0) {
        return 0;
    }
    std::array<std::uint64_t, Bits> counter{};
    const std::size_t preset = (std::size_t{1} << Bits) - 1 - pattern.limit;
    for (unsigned bit = 0; bit < Bits; ++bit) {
        counter[bit] = ((preset >> bit) & 1U) != 0 ? ~std::uint64_t{0} : 0;
    }
    std::uint64_t over = 0;
    for (std::size_t n = pattern.required; n < pattern.length; ++n) {
        const std::size_t i = pattern.order[n];
        std::uint64_t carry = ~window(planes[i], first + i);
        for (unsigned bit = 0; bit < Bits; ++bit) {
            const std::uint64_t next = counter[bit] & carry;
            counter[bit] ^= carry;
            carry = next;
        }
        over |= carry;
        // look now and then whether any start is still in the race
        if (n % 4 == 3 && (candidates & ~over) == 0) {
            return 0;
        }
    }
    return candidates & ~over;
}

std::uint64_t mismatch_positions(const Primer &primer, const Template &target,
                                 std::size_t start) {
    std::uint64_t matched = 0;
    for (std::size_t base = 0; base < base_count; ++base) {
        matched |= target.window(base, start) & primer.plane(base);
    }
    const std::uint64_t all =
        ~std::uint64_t{0} >> (word_bits - primer.length());
    return ~matched & all;
}

template <unsigned Bits>
void scan_pair(const Primer &primer, const Pattern &pattern,
               const TemplateSet &templates, std::size_t index,
               const SearchRules &rules, Match found,
               std::vector<Match> &matches) {
    const Template &target = templates[index];
    const Region range = start_range(target.length(), target.allowed(),
                                     pattern.length, rules.region);
    if (range.begin == range.end) {
        return;
    }
    Planes planes{};
    for (std::size_t i = 0; i < pattern.length; ++i) {
        planes[i] = templates.plane(pattern.code[i], index);
    }
    for (std::size_t first = range.begin; first < range.end;
         first += word_bits) {
        const std::size_t count = std::min(range.end - first, word_bits);
        const std::uint64_t candidates =
            ~std::uint64_t{0} >> (word_bits - count);
        std::uint64_t starts =
            matching_starts<Bits>(pattern, planes, first, candidates);
        for (; starts != 0; starts &= starts - 1) {
            const std::size_t start =
                first + static_cast<std::size_t>(std::countr_zero(starts));
            if (static_cast<std::size_t>(target.n_count(
                    start, pattern.length)) > rules.max_template_n) {
                continue;
            }
            found.start = static_cast<std::uint32_t>(start);
            found.mismatches = mismatch_positions(primer, target, start);
            matches.push_back(found);
        }
    }
}

using PairScan = void (*)(const Primer &, const Pattern &, const TemplateSet &,
                          std::size_t, const SearchRules &, Match,
                          std::vector<Match> &);

// by the counter width that the mismatch limit needs, 0 to 7 bits
PairScan pair_scan(std::size_t limit) {
    static constexpr std::array<PairScan, 8> by_width{
        scan_pair<0>, scan_pair<1>, scan_pair<2>, scan_pair<3>,
        scan_pair<4>, scan_pair<5>, scan_pair<6>, scan_pair<7>};
    return by_width.at(static_cast<std::size_t>(std::bit_width(limit)));
}

} // namespace

void scan(std::span<const Primer> primers, const TemplateSet &templates,
          const SearchRules &rules, ThreadPool &pool, const MatchSink &sink,
          const Control &control) {
    if (primers.size() > std::numeric_limits<std::uint32_t>::max()) {
        throw InvalidSequence("too many primers");
    }
    std::vector<Pattern> patterns;
    patterns.reserve(primers.size());
    for (const Primer &primer : primers) {
        patterns.push_back(prepare(primer, rules));
    }
    // one item per primer and template, so that few primers fill all threads
    // too
    const std::size_t pairs = primers.size() * templates.size();
    const std::size_t chunk = std::clamp<std::size_t>(
        pairs / (std::size_t{64} * pool.size()), 1, 1024);
    std::vector<std::vector<Match>> scratch(pool.size());
    pool.parallel_for(
        pairs, chunk,
        [&](const Chunk &part) {
            std::vector<Match> &matches = scratch[part.worker];
            for (std::size_t pair = part.begin; pair < part.end; ++pair) {
                if (pair % 64 == 0 && part.stop.requested()) {
                    return;
                }
                const std::size_t p = pair / templates.size();
                const std::size_t t = pair % templates.size();
                matches.clear();
                const Match found{static_cast<std::uint32_t>(p),
                                  static_cast<std::uint32_t>(t), 0, 0};
                pair_scan(patterns[p].limit)(primers[p], patterns[p], templates,
                                             t, rules, found, matches);
                if (!matches.empty()) {
                    sink(part.worker, matches);
                }
            }
        },
        control);
}

std::vector<Match> scan_matches(std::span<const Primer> primers,
                                const TemplateSet &templates,
                                const SearchRules &rules, ThreadPool &pool,
                                const Control &control) {
    std::vector<std::vector<Match>> found(pool.size());
    scan(
        primers, templates, rules, pool,
        [&](unsigned worker, std::span<const Match> matches) {
            found[worker].insert(found[worker].end(), matches.begin(),
                                 matches.end());
        },
        control);
    std::vector<Match> result;
    for (const auto &part : found) {
        result.insert(result.end(), part.begin(), part.end());
    }
    std::sort(result.begin(), result.end(), [](const Match &a, const Match &b) {
        return std::tie(a.primer, a.template_index, a.start) <
               std::tie(b.primer, b.template_index, b.start);
    });
    return result;
}

} // namespace openprimer
