// Binding of the thermodynamic computations.

#include <Rcpp.h>

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "bind_common.h"
#include "core/binding_quality.hpp"
#include "core/conditions.hpp"
#include "core/dimer.hpp"
#include "core/duplex_energy.hpp"
#include "core/gate.hpp"
#include "core/execution.hpp"
#include "core/hairpin.hpp"
#include "core/melting.hpp"

// The free energy of primers on binding sites, in kcal/mol at `temperature`
// (K). `sites` is the template as each primer reads it. The concentrations are
// those of the PCR conditions in mol/l, in the order sodium, magnesium,
// potassium, Tris, dNTPs, primer and template. NA where there is no energy.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector
rcpp_binding_energies(const Rcpp::CharacterVector &primers,
                      const Rcpp::CharacterVector &sites,
                      const Rcpp::NumericVector &concentrations,
                      double temperature, int threads) {
    if (primers.size() != sites.size()) {
        Rcpp::stop("every primer needs a site");
    }
    const std::vector<std::string> primer =
        openprimer::r::strings(primers, "primer");
    const std::vector<std::string> site = openprimer::r::strings(sites, "site");
    std::vector<openprimer::BindingPair> pairs(primer.size());
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        pairs[i] = {primer[i], site[i]};
    }
    const openprimer::ThermoConditions conditions =
        openprimer::thermo_conditions(
            openprimer::r::pcr_conditions(concentrations), temperature);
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

// The free energy of primers on binding sites at the annealing temperature, as
// the coverage gate judges it (core/gate.hpp): the stronger of the structure of
// thal and the simple structure, in kcal/mol at `temperature` (K). `sites` is the template as each primer reads it. The concentrations are
// those of the PCR conditions in mol/l, in the order sodium, magnesium,
// potassium, Tris, dNTPs, primer and template. NA where there is no energy.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector
rcpp_gate_energies(const Rcpp::CharacterVector &primers,
                      const Rcpp::CharacterVector &sites,
                      const Rcpp::NumericVector &concentrations,
                      double temperature, int threads) {
    if (primers.size() != sites.size()) {
        Rcpp::stop("every primer needs a site");
    }
    const std::vector<std::string> primer =
        openprimer::r::strings(primers, "primer");
    const std::vector<std::string> site = openprimer::r::strings(sites, "site");
    std::vector<openprimer::BindingPair> pairs(primer.size());
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        pairs[i] = {primer[i], site[i]};
    }
    const openprimer::ThermoConditions conditions =
        openprimer::thermo_conditions(
            openprimer::r::pcr_conditions(concentrations), temperature);
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const std::vector<double> energies = openprimer::gate_energies(
        pairs, conditions, pool, openprimer::r::control(R_PosInf));
    Rcpp::NumericVector result(primers.size());
    for (std::size_t i = 0; i < energies.size(); ++i) {
        result[static_cast<R_xlen_t>(i)] =
            std::isnan(energies[i]) ? NA_REAL : energies[i];
    }
    return result;
}

// The melting temperatures of primers on their exact complements, in C, with
// the enthalpy (cal/mol) and the entropy (cal/(mol K)) of the variant with the
// lowest one. A data frame with the columns lowest, highest, enthalpy and
// entropy; NA for empty primers and for those with too many variants. The
// concentrations are those of rcpp_binding_energies.
// [[Rcpp::export(rng = false)]]
Rcpp::DataFrame
rcpp_melting_temperatures(const Rcpp::CharacterVector &primers,
                          const Rcpp::NumericVector &concentrations,
                          int threads) {
    const std::vector<std::string> sequence =
        openprimer::r::strings(primers, "primer");
    std::vector<std::string_view> views(sequence.begin(), sequence.end());
    openprimer::ThermoConditions conditions = openprimer::thermo_conditions(
        openprimer::r::pcr_conditions(concentrations), 310.15);
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const auto found = openprimer::melting_temperatures(
        views, conditions, pool, openprimer::r::control(R_PosInf));
    const R_xlen_t size = static_cast<R_xlen_t>(found.size());
    Rcpp::NumericVector lowest(size, NA_REAL);
    Rcpp::NumericVector highest(size, NA_REAL);
    Rcpp::NumericVector enthalpy(size, NA_REAL);
    Rcpp::NumericVector entropy(size, NA_REAL);
    const auto value = [](double number) {
        return std::isnan(number) ? static_cast<double>(NA_REAL) : number;
    };
    for (R_xlen_t i = 0; i < size; ++i) {
        const auto &one = found[static_cast<std::size_t>(i)];
        if (one) {
            lowest[i] = value(one->lowest);
            highest[i] = value(one->highest);
            enthalpy[i] = value(one->enthalpy);
            entropy[i] = value(one->entropy);
        }
    }
    return Rcpp::DataFrame::create(
        Rcpp::Named("lowest") = lowest, Rcpp::Named("highest") = highest,
        Rcpp::Named("enthalpy") = enthalpy, Rcpp::Named("entropy") = entropy);
}

// The hairpins of primers, in kcal/mol (0 where nothing folds) at the
// temperature of every primer in K, with the structure in dot-bracket
// notation if `structures`. NA for empty primers and for primers with more than
// 60 bases or too many variants. The concentrations are those of
// rcpp_binding_energies.
// [[Rcpp::export(rng = false)]]
Rcpp::DataFrame rcpp_primer_hairpins(const Rcpp::CharacterVector &primers,
                                     const Rcpp::NumericVector &temperatures,
                                     const Rcpp::NumericVector &concentrations,
                                     bool structures, int threads) {
    if (primers.size() != temperatures.size()) {
        Rcpp::stop("every primer needs a temperature");
    }
    const std::vector<std::string> sequence =
        openprimer::r::strings(primers, "primer");
    std::vector<openprimer::HairpinQuery> queries(sequence.size());
    for (std::size_t i = 0; i < queries.size(); ++i) {
        queries[i] = {sequence[i], temperatures[static_cast<R_xlen_t>(i)]};
    }
    const openprimer::ThermoConditions conditions =
        openprimer::thermo_conditions(
            openprimer::r::pcr_conditions(concentrations), 310.15);
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const auto found =
        openprimer::primer_hairpins(queries, conditions, structures, pool,
                                    openprimer::r::control(R_PosInf));
    const R_xlen_t size = static_cast<R_xlen_t>(found.size());
    Rcpp::NumericVector energy(size, NA_REAL);
    Rcpp::CharacterVector structure(size, NA_STRING);
    for (R_xlen_t i = 0; i < size; ++i) {
        const auto &one = found[static_cast<std::size_t>(i)];
        if (one) {
            energy[i] = one->free_energy;
            if (structures) {
                structure[i] = one->pairs;
            }
        }
    }
    return Rcpp::DataFrame::create(Rcpp::Named("free_energy") = energy,
                                   Rcpp::Named("structure") = structure,
                                   Rcpp::Named("stringsAsFactors") = false);
}

// The dimers of pairs of primers, in kcal/mol at the temperature given in K
// (0 where nothing pairs),
// with the structure as three lines of text if `structures`. NA for empty
// primers, primers with more than 60 bases and pairs with too many variants.
// The concentrations are those of rcpp_binding_energies. With `first_end`, only
// structures with a paired 3' end of the first primer count, without text.
// [[Rcpp::export(rng = false)]]
Rcpp::DataFrame rcpp_dimer_energies(const Rcpp::CharacterVector &first,
                                    const Rcpp::CharacterVector &second,
                                    const Rcpp::NumericVector &concentrations,
                                    double temperature, bool structures,
                                    int threads, bool first_end = false) {
    if (first.size() != second.size()) {
        Rcpp::stop("every primer needs a partner");
    }
    const std::vector<std::string> one =
        openprimer::r::strings(first, "primer");
    const std::vector<std::string> two =
        openprimer::r::strings(second, "primer");
    std::vector<openprimer::DimerQuery> queries(one.size());
    for (std::size_t i = 0; i < queries.size(); ++i) {
        queries[i] = {one[i], two[i]};
    }
    const openprimer::ThermoConditions conditions =
        openprimer::thermo_conditions(
            openprimer::r::pcr_conditions(concentrations), temperature);
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const auto found = openprimer::dimers(queries, conditions, structures, pool,
                                          openprimer::r::control(R_PosInf),
                                          first_end);
    const R_xlen_t size = static_cast<R_xlen_t>(found.size());
    Rcpp::NumericVector energy(size, NA_REAL);
    Rcpp::CharacterVector structure(size, NA_STRING);
    for (R_xlen_t i = 0; i < size; ++i) {
        const auto &pair = found[static_cast<std::size_t>(i)];
        if (pair) {
            energy[i] = pair->free_energy;
            if (structures) {
                structure[i] = pair->text;
            }
        }
    }
    return Rcpp::DataFrame::create(Rcpp::Named("free_energy") = energy,
                                   Rcpp::Named("structure") = structure,
                                   Rcpp::Named("stringsAsFactors") = false);
}

// The quality weight of binding events by free energy (kcal/mol at 37 C) and
// number of mismatches, see core/binding_quality.hpp.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector rcpp_binding_quality(const Rcpp::NumericVector &free_energy,
                                         const Rcpp::IntegerVector &mismatches,
                                         double cutoff, double saturation,
                                         double mismatch_factor) {
    if (free_energy.size() != mismatches.size()) {
        Rcpp::stop("every free energy needs a number of mismatches");
    }
    openprimer::QualityRules rules;
    rules.cutoff = cutoff;
    rules.saturation = saturation;
    rules.mismatch_factor = mismatch_factor;
    try {
        rules.check();
    } catch (const std::invalid_argument &problem) {
        Rcpp::stop("%s", problem.what());
    }
    Rcpp::NumericVector result(free_energy.size());
    for (R_xlen_t i = 0; i < free_energy.size(); ++i) {
        const int count = mismatches[i];
        if (count == NA_INTEGER || count < 0) {
            Rcpp::stop("the number of mismatches must not be negative or NA");
        }
        result[i] = openprimer::binding_quality(
            free_energy[i], static_cast<unsigned>(count), rules);
    }
    return result;
}
