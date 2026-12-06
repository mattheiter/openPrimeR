#ifndef OPENPRIMER_CORE_MELTING_HPP
#define OPENPRIMER_CORE_MELTING_HPP

// The melting temperature of a primer on its exact complement, by the nearest
// neighbour model of SantaLucia (1998) with its salt correction, as in
// Primer3's oligotm and thal (they agree). The oligonucleotide concentration of
// the conditions is the primer concentration, the other strand is in no excess
// (Primer3 convention), which gives 5 to 6 C higher values than MELTING of v1
// with the same inputs (ticket E4-04). A primer with k variants is a mixture,
// so each variant is at the concentration divided by k (ticket E6-07).

#include <optional>
#include <span>
#include <string_view>
#include <vector>

#include "core/execution.hpp"
#include "core/thermo.hpp"

namespace openprimer {

struct Melting {
    double lowest = 0;   // lowest melting temperature of the variants, C
    double highest = 0;  // highest melting temperature of the variants, C
    double enthalpy = 0; // of the variant with the lowest one, cal/mol
    double entropy = 0;  // cal/(mol K), NaN beyond max_structure_length bases
};

// `primer` is 5' to 3' in IUPAC codes. Nothing if it is empty or has more
// variants than max_variants. The temperature of the conditions is not used.
// Throws std::invalid_argument for symbols that are no IUPAC codes.
std::optional<Melting> melting(std::string_view primer,
                               const ThermoConditions &conditions);

// One result per primer; every distinct sequence is computed once.
std::vector<std::optional<Melting>>
melting_temperatures(std::span<const std::string_view> primers,
                     const ThermoConditions &conditions, ThreadPool &pool,
                     const Control &control = {});

} // namespace openprimer

#endif
