#ifndef OPENPRIMER_CORE_SCAN_HPP
#define OPENPRIMER_CORE_SCAN_HPP

// The full search: every primer at every start position that the rules leave.
// Used where an index does not help (many mismatches, few primers). It tests at
// least 64 start positions at once, counting their mismatches in bit-sliced
// counters, and more where the processor can.

#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>

#include "core/execution.hpp"
#include "core/search.hpp"

namespace openprimer {

// How many start positions are tested at once. The kernels find the same
// matches. All are plain C++ with the vector types of GCC and Clang; which one
// the processor can run is asked when the program runs, so that builds need no
// CPU flags.
enum class ScanKernel : std::uint8_t {
    automatic, // the widest that can run here
    words,     // 64, everywhere
    pairs,     // 128: SSE2 on x86-64, NEON on 64-bit ARM
    quads      // 256: AVX2; not on Windows, where GCC misaligns such registers
};

// whether this build and processor can run the kernel
bool scan_kernel_available(ScanKernel kernel) noexcept;

// the kernel that `automatic` stands for
ScanKernel best_scan_kernel() noexcept;

// hands all matches of the selected primers on the templates to the sink; a
// match names a primer by its position in `primers`
void scan_selected(std::span<const Primer> primers,
                   std::span<const std::uint32_t> selected,
                   const TemplateSet &templates, const SearchRules &rules,
                   ThreadPool &pool, const MatchSink &sink,
                   const Control &control = {},
                   ScanKernel kernel = ScanKernel::automatic);

// The same for one primer on some of the templates, named in `indices`; its
// matches name the primer 0. Every index is handed to one worker.
void scan_templates(const Primer &primer,
                    std::span<const std::uint32_t> indices,
                    const TemplateSet &templates, const SearchRules &rules,
                    ThreadPool &pool, const MatchSink &sink,
                    const Control &control = {},
                    ScanKernel kernel = ScanKernel::automatic);

// a primer and a template
struct PrimerTemplate {
    std::uint32_t primer;
    std::uint32_t tmpl;
};

// called with the matches of the pair at `item`, if it has any; from the
// threads of the pool
using PairSink = std::function<void(unsigned worker, std::size_t item,
                                    std::span<const Match> matches)>;

// The same for single pairs of a primer and a template; a match names the
// primer by its position in `primers`. Every pair is handed to one worker.
void scan_pairs(std::span<const Primer> primers,
                std::span<const PrimerTemplate> pairs,
                const TemplateSet &templates, const SearchRules &rules,
                ThreadPool &pool, const PairSink &sink,
                const Control &control = {},
                ScanKernel kernel = ScanKernel::automatic);

} // namespace openprimer

#endif
