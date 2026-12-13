#include "core/scan.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstring>
#include <stdexcept>
#include <type_traits>

// vector types: GCC and Clang, which are all that R is built with
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__aarch64__))
#define OPENPRIMER_SCAN_PAIRS
#endif
#if defined(__GNUC__) && defined(__x86_64__) && !defined(_WIN32)
#define OPENPRIMER_SCAN_QUADS
#endif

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

using Planes = std::array<const std::uint64_t *, max_primer_length>;

// Several words of 64 start positions, side by side in one register. They are
// handled by reference only: passing them by value between functions compiled
// for different processors is not portable.
#ifdef OPENPRIMER_SCAN_PAIRS
using Pair = std::uint64_t __attribute__((vector_size(16)));
#endif
#ifdef OPENPRIMER_SCAN_QUADS
using Quad = std::uint64_t __attribute__((vector_size(32)));
#endif

template <class Block>
constexpr std::size_t words_in = sizeof(Block) / sizeof(std::uint64_t);

// the helpers of the kernels are inlined into them, so that they are compiled
// for the processor of the kernel
#if defined(__GNUC__)
#define OPENPRIMER_INLINE inline __attribute__((always_inline))
#else
#define OPENPRIMER_INLINE inline
#endif

// bit b of word w of `out` is bit position + 64 w + b of the plane
template <class Block>
OPENPRIMER_INLINE void window(const std::uint64_t *plane, std::size_t position,
                              Block &out) {
    if constexpr (std::is_same_v<Block, std::uint64_t>) {
        out = plane_window(plane, position);
    } else {
        const std::size_t word = position / word_bits;
        const std::size_t shift = position % word_bits;
        Block low;
        Block high;
        std::memcpy(&low, plane + word, sizeof(Block));
        std::memcpy(&high, plane + word + 1, sizeof(Block));
        out = (low >> shift) | ((high << 1U) << (word_bits - 1 - shift));
    }
}

template <class Block> OPENPRIMER_INLINE bool any(const Block &block) {
    if constexpr (std::is_same_v<Block, std::uint64_t>) {
        return block != 0;
    } else {
        std::uint64_t together = 0;
        for (std::size_t w = 0; w < words_in<Block>; ++w) {
            together |= block[w];
        }
        return together != 0;
    }
}

// Of the starts first + b, for the bits b of `starts`, leaves those at which
// the primer meets the position and mismatch rules. A counter of `Bits` bits
// per start is preset so that it overflows with the first mismatch beyond the
// limit.
template <unsigned Bits, class Block>
OPENPRIMER_INLINE void matching_starts(const Pattern &pattern,
                                       const Planes &planes, std::size_t first,
                                       Block &starts) {
    Block matched;
    for (std::size_t n = 0; n < pattern.required; ++n) {
        const std::size_t i = pattern.order[n];
        window(planes[i], first + i, matched);
        starts &= matched;
    }
    if (!any(starts)) {
        return;
    }
    // NOLINTNEXTLINE(modernize-avoid-c-arrays): vector types in std::array warn
    Block counter[Bits == 0 ? 1 : Bits] = {};
    const std::size_t preset = (std::size_t{1} << Bits) - 1 - pattern.limit;
    for (unsigned bit = 0; bit < Bits; ++bit) {
        if (((preset >> bit) & 1U) != 0) {
            counter[bit] = ~counter[bit];
        }
    }
    Block over = {};
    for (std::size_t n = pattern.required; n < pattern.length; ++n) {
        const std::size_t i = pattern.order[n];
        window(planes[i], first + i, matched);
        Block carry = ~matched;
        for (unsigned bit = 0; bit < Bits; ++bit) {
            const Block next = counter[bit] & carry;
            counter[bit] ^= carry;
            carry = next;
        }
        over |= carry;
        // look now and then whether any start is still in the race
        if (n % 4 == 3) {
            const Block left = starts & ~over;
            if (!any(left)) {
                starts = left;
                return;
            }
        }
    }
    starts &= ~over;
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

// all matches of one primer on one template
template <unsigned Bits, class Block>
OPENPRIMER_INLINE void
scan_template(const Primer &primer, const Pattern &pattern,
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
    const auto report = [&](std::size_t first, std::uint64_t starts) {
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
    };
    std::size_t first = range.begin;
    if constexpr (!std::is_same_v<Block, std::uint64_t>) {
        // whole blocks only: they never reach past the words of the template
        constexpr std::size_t size = words_in<Block> * word_bits;
        for (; first + size <= range.end; first += size) {
            Block starts = {};
            starts = ~starts;
            matching_starts<Bits>(pattern, planes, first, starts);
            if (any(starts)) {
                for (std::size_t w = 0; w < words_in<Block>; ++w) {
                    report(first + (w * word_bits), starts[w]);
                }
            }
        }
    }
    for (; first < range.end; first += word_bits) {
        const std::size_t count = std::min(range.end - first, word_bits);
        std::uint64_t starts = ~std::uint64_t{0} >> (word_bits - count);
        matching_starts<Bits>(pattern, planes, first, starts);
        report(first, starts);
    }
}

using PairScan = void (*)(const Primer &, const Pattern &, const TemplateSet &,
                          std::size_t, const SearchRules &, Match,
                          std::vector<Match> &);

// the kernels, each compiled for the instructions that it uses
struct Words {
    template <unsigned Bits>
    static void scan(const Primer &primer, const Pattern &pattern,
                     const TemplateSet &templates, std::size_t index,
                     const SearchRules &rules, Match found,
                     std::vector<Match> &matches) {
        scan_template<Bits, std::uint64_t>(primer, pattern, templates, index,
                                           rules, found, matches);
    }
};

#ifdef OPENPRIMER_SCAN_PAIRS
struct Pairs {
    template <unsigned Bits>
    static void scan(const Primer &primer, const Pattern &pattern,
                     const TemplateSet &templates, std::size_t index,
                     const SearchRules &rules, Match found,
                     std::vector<Match> &matches) {
        scan_template<Bits, Pair>(primer, pattern, templates, index, rules,
                                  found, matches);
    }
};
#endif

#ifdef OPENPRIMER_SCAN_QUADS
struct Quads {
    template <unsigned Bits>
    __attribute__((target("avx2,popcnt"))) static void
    scan(const Primer &primer, const Pattern &pattern,
         const TemplateSet &templates, std::size_t index,
         const SearchRules &rules, Match found, std::vector<Match> &matches) {
        scan_template<Bits, Quad>(primer, pattern, templates, index, rules,
                                  found, matches);
    }
};
#endif

// by the counter width that the mismatch limit needs, 0 to 7 bits
template <class Kernel> PairScan by_width(std::size_t limit) {
    static constexpr std::array<PairScan, 8> scans{
        &Kernel::template scan<0>, &Kernel::template scan<1>,
        &Kernel::template scan<2>, &Kernel::template scan<3>,
        &Kernel::template scan<4>, &Kernel::template scan<5>,
        &Kernel::template scan<6>, &Kernel::template scan<7>};
    return scans.at(static_cast<std::size_t>(std::bit_width(limit)));
}

PairScan pair_scan(ScanKernel kernel, std::size_t limit) {
    switch (kernel) {
#ifdef OPENPRIMER_SCAN_QUADS
    case ScanKernel::quads:
        return by_width<Quads>(limit);
#endif
#ifdef OPENPRIMER_SCAN_PAIRS
    case ScanKernel::pairs:
        return by_width<Pairs>(limit);
#endif
    default:
        return by_width<Words>(limit);
    }
}

} // namespace

bool scan_kernel_available(ScanKernel kernel) noexcept {
    if (kernel == ScanKernel::pairs) {
#ifdef OPENPRIMER_SCAN_PAIRS
        return true;
#else
        return false;
#endif
    }
    if (kernel == ScanKernel::quads) {
#ifdef OPENPRIMER_SCAN_QUADS
        return __builtin_cpu_supports("avx2") != 0 &&
               __builtin_cpu_supports("popcnt") != 0;
#else
        return false;
#endif
    }
    return true;
}

ScanKernel best_scan_kernel() noexcept {
    for (const ScanKernel kernel : {ScanKernel::quads, ScanKernel::pairs}) {
        if (scan_kernel_available(kernel)) {
            return kernel;
        }
    }
    return ScanKernel::words;
}

namespace {

ScanKernel resolve(ScanKernel kernel) {
    if (kernel == ScanKernel::automatic) {
        return best_scan_kernel();
    }
    if (!scan_kernel_available(kernel)) {
        throw std::invalid_argument(
            "this processor cannot run the scan kernel");
    }
    return kernel;
}

} // namespace

void scan_templates(const Primer &primer,
                    std::span<const std::uint32_t> indices,
                    const TemplateSet &templates, const SearchRules &rules,
                    ThreadPool &pool, const MatchSink &sink,
                    const Control &control, ScanKernel kernel) {
    const Pattern pattern = prepare(primer, rules);
    const PairScan scan_one = pair_scan(resolve(kernel), pattern.limit);
    std::vector<std::vector<Match>> scratch(pool.size());
    pool.parallel_for(
        indices.size(), 16,
        [&](const Chunk &part) {
            std::vector<Match> &matches = scratch[part.worker];
            for (std::size_t item = part.begin; item < part.end; ++item) {
                if (part.stop.requested()) {
                    return;
                }
                matches.clear();
                const std::uint32_t t = indices[item];
                scan_one(primer, pattern, templates, t, rules,
                         Match{0, t, 0, 0}, matches);
                if (!matches.empty()) {
                    sink(part.worker, matches);
                }
            }
        },
        control);
}

void scan_pairs(std::span<const Primer> primers,
                std::span<const PrimerTemplate> pairs,
                const TemplateSet &templates, const SearchRules &rules,
                ThreadPool &pool, const PairSink &sink, const Control &control,
                ScanKernel kernel) {
    kernel = resolve(kernel);
    std::vector<std::vector<Match>> scratch(pool.size());
    // the pattern of the primer a worker looked at last: the pairs of one
    // primer come one after another
    struct Last {
        std::size_t primer = static_cast<std::size_t>(-1);
        Pattern pattern;
    };
    std::vector<Last> last(pool.size());
    pool.parallel_for(
        pairs.size(), 16,
        [&](const Chunk &part) {
            std::vector<Match> &matches = scratch[part.worker];
            Last &own = last[part.worker];
            for (std::size_t item = part.begin; item < part.end; ++item) {
                if (part.stop.requested()) {
                    return;
                }
                const auto [p, t] = pairs[item];
                if (own.primer != p) {
                    own.primer = p;
                    own.pattern = prepare(primers[p], rules);
                }
                matches.clear();
                pair_scan(kernel, own.pattern.limit)(
                    primers[p], own.pattern, templates, t, rules,
                    Match{p, t, 0, 0}, matches);
                if (!matches.empty()) {
                    sink(part.worker, item, matches);
                }
            }
        },
        control);
}

void scan_selected(std::span<const Primer> primers,
                   std::span<const std::uint32_t> selected,
                   const TemplateSet &templates, const SearchRules &rules,
                   ThreadPool &pool, const MatchSink &sink,
                   const Control &control, ScanKernel kernel) {
    kernel = resolve(kernel);
    std::vector<Pattern> patterns;
    patterns.reserve(selected.size());
    for (const std::uint32_t p : selected) {
        patterns.push_back(prepare(primers[p], rules));
    }
    // One item per primer and 64 templates: few primers fill all threads too,
    // and a worker has the templates of a word of coverage to itself.
    const std::size_t groups = (templates.size() + word_bits - 1) / word_bits;
    const std::size_t items = selected.size() * groups;
    const std::size_t chunk =
        std::clamp<std::size_t>(items / (std::size_t{64} * pool.size()), 1, 16);
    std::vector<std::vector<Match>> scratch(pool.size());
    pool.parallel_for(
        items, chunk,
        [&](const Chunk &part) {
            std::vector<Match> &matches = scratch[part.worker];
            for (std::size_t item = part.begin; item < part.end; ++item) {
                const std::size_t n = item / groups;
                const std::size_t first = (item % groups) * word_bits;
                const std::size_t last =
                    std::min(first + word_bits, templates.size());
                const std::uint32_t p = selected[n];
                const PairScan scan_one = pair_scan(kernel, patterns[n].limit);
                for (std::size_t t = first; t < last; ++t) {
                    if (part.stop.requested()) {
                        return;
                    }
                    matches.clear();
                    const Match found{p, static_cast<std::uint32_t>(t), 0, 0};
                    scan_one(primers[p], patterns[n], templates, t, rules,
                             found, matches);
                    if (!matches.empty()) {
                        sink(part.worker, matches);
                    }
                }
            }
        },
        control);
}

} // namespace openprimer
