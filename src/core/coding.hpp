#ifndef OPENPRIMER_CORE_CODING_HPP
#define OPENPRIMER_CORE_CODING_HPP

// What a mismatched primer does to the protein. The primer writes its own
// sequence into the product, so where a binding region is expressed, a site
// with mismatches only counts if the product reads the same amino acids as the
// template. The standard genetic code is used.
//
// Every codon with a mismatched position is checked as a whole, also where the
// primer covers only a part of it. A site passes a codon if some variant of the
// primer among those that bind best reads the template's amino acid, whichever
// of its possible bases the template has. Bases beyond the ends of a template
// could be any.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>

#include "core/matching.hpp"
#include "core/sequence.hpp"

namespace openprimer {

enum class CodingState : std::uint8_t {
    not_expressed, // mismatches do not matter
    unknown,       // expressed, but the codons are not known: no mismatches
    coding         // expressed, with the codons given below
};

// how the forward strand of a template is translated
struct Coding {
    CodingState state = CodingState::unknown;
    std::size_t begin = 0;  // the first position that is translated
    std::uint8_t phase = 0; // codons start at positions phase + 3 k
};

// the amino acid of three bases (0 A, 1 C, 2 G, 3 T), '*' for a stop
char amino_acid(unsigned first, unsigned second, unsigned third) noexcept;

// The only one of the three frames in which the sequence has no stop codon, or
// nothing if there is none or more than one. A codon with ambiguity codes is a
// stop if everything it can read is one.
std::optional<std::uint8_t> detect_frame(std::span<const BaseMask> sequence);

// Whether a match of a primer on an oriented template keeps the amino acids.
// `coding` describes the forward strand; `reversed` says that the template the
// primer was searched on is its reverse complement.
bool keeps_amino_acids(const Template &target, const Primer &primer,
                       const Match &match, const Coding &coding, bool reversed);

} // namespace openprimer

#endif
