#ifndef OPENPRIMER_CORE_VARIANTS_HPP
#define OPENPRIMER_CORE_VARIANTS_HPP

// The unambiguous sequences that stand for ambiguous ones where a free energy
// or melting temperature is computed, thal pairing only A, C, G and T.
//
// Which variant counts:
// - primer on a binding site: the strongest (lowest free energy) over the
//   variants of both, as a degenerate primer is a mixture and the search lets
//   an ambiguous template base match whatever it stands for;
// - dimers and hairpins: the worst, which is the lowest free energy too.
//
// The number of variants grows exponentially, so every expansion has a limit,
// beyond which there is no result.

#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "core/sequence.hpp"

namespace openprimer {

// the most variants, or pairs of variants, of one computation
constexpr std::size_t max_variants = 1024;

// all sequences a sequence of codes stands for, in a fixed order, or nothing
// if there are more than `limit`
std::optional<std::vector<std::string>>
variants(std::span<const BaseMask> codes, std::size_t limit = max_variants);

// In an oligo given to oligo_variants, a base that pairs with nothing: an N of
// a 5' tail (a random barcode or spacer), which would otherwise be expanded
// into all four bases.
constexpr char unpaired_symbol = '.';

// The variants of an oligo (IUPAC codes and unpaired_symbol) as thal takes
// them: at every unpaired position they have an N, which pairs with nothing.
// Nothing if there are more than `limit`. Throws InvalidSequence, naming the
// sequence, for any other symbol.
std::optional<std::vector<std::string>>
oligo_variants(std::string_view oligo, std::string_view name,
               std::size_t limit = max_variants);

struct SiteVariant {
    std::string primer; // 5' to 3'
    std::string site;   // the template as the primer reads it, 5' to 3'
};

// The variants of a primer on a site of the same length, aligned position by
// position as the search finds them: primer code i matches site code i if they
// share a base. The site is what the primer equals where it matches; the strand
// it anneals to is its reverse complement.
//
// All combinations, unless there are more than `limit`. Then, where the two
// codes share bases, only the variants that pair there are listed, and all
// combinations elsewhere. That can miss the strongest duplex, by a few tenths
// of a kcal/mol where an unpaired end is more stable than a pair. Nothing if
// even those are more than `limit`. Throws std::invalid_argument if the lengths
// differ.
std::optional<std::vector<SiteVariant>>
site_variants(std::span<const BaseMask> primer, std::span<const BaseMask> site,
              std::size_t limit = max_variants);

} // namespace openprimer

#endif
