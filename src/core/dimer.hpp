#ifndef OPENPRIMER_CORE_DIMER_HPP
#define OPENPRIMER_CORE_DIMER_HPP

// Dimers of two primers (or of one with itself): the free energy of the most
// stable structure in which they pair anywhere, from thal with DNA parameters,
// at the temperature of the conditions. Ambiguous primers count by their most
// stable pair of variants (the worst case). The energy of a pair does not
// depend on the order of the primers.

#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "core/execution.hpp"
#include "core/thermo.hpp"

namespace openprimer {

// Pairs of variants that are checked at most; a pair with more is not computed.
constexpr std::size_t max_dimer_variant_pairs = 4096;

struct Dimer {
    double free_energy = 0; // kcal/mol, at most 0
    std::string text;       // see DrawnDimer, only if asked for
};

// `first` and `second` are 5' to 3' in IUPAC codes. 0 if no structure forms.
// Nothing if either is empty or has more than max_structure_length bases, or if
// the variants of both make more than max_dimer_variant_pairs pairs. Throws
// std::invalid_argument for symbols that are no IUPAC codes.
// With `first_end`, only structures count in which the 3' end of `first` is
// paired, so that a polymerase could extend it; then the order of the primers
// matters, and there is no structure text.
// With `stop`, the search for the strongest pair of variants gives up when the
// signal comes (the result is then of no use).
std::optional<Dimer> dimer(std::string_view first, std::string_view second,
                           const ThermoConditions &conditions,
                           bool structure = false,
                           const StopSignal *stop = nullptr,
                           bool first_end = false);

struct DimerQuery {
    std::string_view first;
    std::string_view second;
};

// One result per query; distinct pairs are computed once, on the pool. Throws
// std::invalid_argument, naming the query, for a symbol that is no IUPAC code.
// Without `structure` and `first_end`, a pair and the same pair the other way
// round count as one.
std::vector<std::optional<Dimer>> dimers(std::span<const DimerQuery> queries,
                                         const ThermoConditions &conditions,
                                         bool structure, ThreadPool &pool,
                                         const Control &control = {},
                                         bool first_end = false);

} // namespace openprimer

#endif
