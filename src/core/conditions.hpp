#ifndef OPENPRIMER_CORE_CONDITIONS_HPP
#define OPENPRIMER_CORE_CONDITIONS_HPP

// From the PCR conditions of the settings to the conditions of thal.
//
// Range: thal takes enthalpy and entropy as independent of the temperature, so
// energies far from 37 C are extrapolations. The nearest-neighbor model holds
// for short strands: one of two must have at most 60 nt (see thermo.hpp), so a
// primer of 61 to max_primer_length bases on its site has no energy.

#include "core/thermo.hpp"

namespace openprimer {

// concentrations in mol/l, named as in PCR_Conditions; the defaults are those
// of the class
struct PcrConditions {
    double sodium = 0;
    double magnesium = 0.0015;
    double potassium = 0.05;
    double tris = 0;
    // all four together, 0.2 mM each, as in a usual Taq reaction
    double dntp = 0.0008;
    double primer = 2e-7;
    // not used by any free energy
    double template_dna = 1.28e-11;
};

// Monovalent cations are sodium, potassium and half the Tris (about half of it
// is protonated near pH 8). Magnesium is passed on as it is: thal subtracts the
// dNTPs, which bind it, and converts the rest to sodium with the formula of
// von Ahsen et al. The oligonucleotide concentration, which only melting
// temperatures depend on, is that of the primer.
//
// Throws std::invalid_argument for negative or infinite concentrations, no
// primer, or no monovalent cations and no more magnesium than dNTPs (thal
// takes the logarithm of the cations that the dNTPs leave free).
ThermoConditions thermo_conditions(const PcrConditions &pcr,
                                   double temperature = 310.15);

} // namespace openprimer

#endif
