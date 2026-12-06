#ifndef OPENPRIMER_CORE_HAIRPIN_HPP
#define OPENPRIMER_CORE_HAIRPIN_HPP

// Hairpins of primers: the free energy of the most stable structure that the
// primer forms with itself, from thal with DNA parameters, at the temperature
// of the conditions. For an ambiguous primer the most stable of its variants
// counts (the worst case). A primer without a structure, or one with a positive
// free energy, has 0, which is the free energy of the unfolded strand.

#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "core/execution.hpp"
#include "core/thermo.hpp"

namespace openprimer {

struct PrimerHairpin {
    double free_energy = 0; // kcal/mol, at most 0
    std::string pairs;      // dot-bracket of the variant, if asked for
};

// `primer` is 5' to 3' in IUPAC codes. Nothing for an empty primer, one with
// more than max_structure_length bases or more variants than max_variants.
// With `structure`, the pairs of the variant with the lowest energy, all dots
// if there is none. Throws std::invalid_argument for symbols that are no IUPAC
// codes.
std::optional<PrimerHairpin> primer_hairpin(std::string_view primer,
                                            const ThermoConditions &conditions,
                                            bool structure = false);

// One primer and the temperature, in K, at which to fold it.
struct HairpinQuery {
    std::string_view primer;
    double temperature;
};

// One result per query; every distinct pair of primer and temperature is
// computed once, on the pool. The temperature of `conditions` is not used.
std::vector<std::optional<PrimerHairpin>>
primer_hairpins(std::span<const HairpinQuery> queries,
                const ThermoConditions &conditions, bool structure,
                ThreadPool &pool, const Control &control = {});

} // namespace openprimer

#endif
