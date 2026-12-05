#ifndef OPENPRIMER_CORE_STRING_PROPERTIES_HPP
#define OPENPRIMER_CORE_STRING_PROPERTIES_HPP

// Properties of a primer that follow from its sequence alone. A degenerate
// primer stands for all sequences its IUPAC codes allow; each property says how
// it summarizes them. Forward and reverse primers are treated alike: sequences
// are read from 5' to 3'.

#include <cstddef>
#include <string_view>

namespace openprimer {

struct StringProperties {
    std::size_t length = 0;
    // G and C in a row at the 3' end, looking at the last 5 positions: the
    // longest of the variants if one has more than 3, else the shortest
    std::size_t gc_clamp = 0;
    // mean share of G and C over the variants; 0 for an empty sequence
    double gc_ratio = 0;
    // longest run of one base in any variant
    std::size_t runs = 0;
    // most copies in a row of one dinucleotide (such as ATATAT: 3) in any
    // variant
    std::size_t repeats = 0;
};

// throws InvalidSequence, naming the sequence
StringProperties string_properties(std::string_view sequence,
                                   std::string_view name);

} // namespace openprimer

#endif
