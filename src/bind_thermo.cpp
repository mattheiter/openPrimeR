// Binding of the thermodynamic computations.

#include <Rcpp.h>

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "bind_common.h"
#include "core/conditions.hpp"
#include "core/duplex_energy.hpp"
#include "core/execution.hpp"

// The free energy of primers on binding sites, in kcal/mol at `temperature`
// (K). `sites` is the template as each primer reads it. The concentrations are
// those of the PCR conditions in mol/l, in the order sodium, magnesium,
// potassium, Tris, primer and template. NA where there is no energy.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector
rcpp_binding_energies(const Rcpp::CharacterVector &primers,
                      const Rcpp::CharacterVector &sites,
                      const Rcpp::NumericVector &concentrations,
                      double temperature, int threads) {
    if (primers.size() != sites.size()) {
        Rcpp::stop("every primer needs a site");
    }
    if (concentrations.size() != 6) {
        Rcpp::stop("six concentrations are needed");
    }
    const std::vector<std::string> primer =
        openprimer::r::strings(primers, "primer");
    const std::vector<std::string> site = openprimer::r::strings(sites, "site");
    std::vector<openprimer::BindingPair> pairs(primer.size());
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        pairs[i] = {primer[i], site[i]};
    }
    const openprimer::ThermoConditions conditions =
        openprimer::thermo_conditions({.sodium = concentrations[0],
                                       .magnesium = concentrations[1],
                                       .potassium = concentrations[2],
                                       .tris = concentrations[3],
                                       .primer = concentrations[4],
                                       .template_dna = concentrations[5]},
                                      temperature);
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const std::vector<double> energies = openprimer::binding_energies(
        pairs, conditions, pool, openprimer::r::control(R_PosInf));
    Rcpp::NumericVector result(primers.size());
    for (std::size_t i = 0; i < energies.size(); ++i) {
        result[static_cast<R_xlen_t>(i)] =
            std::isnan(energies[i]) ? NA_REAL : energies[i];
    }
    return result;
}
