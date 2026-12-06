#ifndef OPENPRIMER_CORE_DUPLEX_ENERGY_HPP
#define OPENPRIMER_CORE_DUPLEX_ENERGY_HPP

// The free energy of a primer on its binding site, from thal on the primer and
// the strand it anneals to, which is the reverse complement of the site. Only
// the site is considered, not the bases of the template around it.

#include <optional>
#include <span>
#include <string_view>
#include <vector>

#include "core/execution.hpp"
#include "core/sequence.hpp"
#include "core/thermo.hpp"

namespace openprimer {

// a primer and the template as the primer reads it, both 5' to 3' and of the
// same length, in IUPAC codes
struct BindingPair {
    std::string_view primer;
    std::string_view site;
};

// In kcal/mol, at the temperature of the conditions: the strongest over the
// variants of both (see variants.hpp), 0 if nothing pairs. Nothing if there are
// too many variants or the sequences have more than max_structure_length bases.
// Throws std::invalid_argument if the lengths differ.
std::optional<double> binding_energy(std::span<const BaseMask> primer,
                                     std::span<const BaseMask> site,
                                     const ThermoConditions &conditions);

// binding_energy of every pair, computed once for pairs that occur several
// times; NaN where there is none. Throws InvalidSequence, naming the element
// counted from 1.
std::vector<double> binding_energies(std::span<const BindingPair> pairs,
                                     const ThermoConditions &conditions,
                                     ThreadPool &pool,
                                     const Control &control = {});

} // namespace openprimer

#endif
