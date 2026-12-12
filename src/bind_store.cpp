// Binding of the property store (ticket E5-01). The R side is in
// R/property_store.R.

#include <Rcpp.h>

#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "bind_common.h"
#include "core/conditions.hpp"
#include "core/evaluation.hpp"
#include "core/execution.hpp"
#include "core/property_store.hpp"

namespace {

using Store = openprimer::PropertyStore;

Store &store_of(SEXP handle) {
    const Rcpp::XPtr<Store> pointer(handle);
    if (pointer.get() == nullptr) {
        Rcpp::stop("the property store is no longer valid");
    }
    return *pointer;
}

} // namespace

// A store of the properties of these primers; NA is an error.
// [[Rcpp::export(rng = false)]]
SEXP rcpp_store_new(const Rcpp::CharacterVector &sequences) {
    return Rcpp::XPtr<Store>(
        new Store(openprimer::r::strings(sequences, "primer")), true);
}

// Adds primers to a store and returns their rows (counted from 1): the row of
// a primer that is in the store already, a new one otherwise.
// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector rcpp_store_add(SEXP pointer,
                                   const Rcpp::CharacterVector &sequences) {
    Store &store = store_of(pointer);
    const std::vector<std::size_t> rows =
        store.add(openprimer::r::strings(sequences, "primer"));
    Rcpp::IntegerVector result(static_cast<R_xlen_t>(rows.size()));
    for (std::size_t i = 0; i < rows.size(); ++i) {
        result[static_cast<R_xlen_t>(i)] = static_cast<int>(rows[i] + 1);
    }
    return result;
}

// The values of a property for rows (counted from 1; all rows if empty), and
// what they were computed under: the PCR concentrations of
// rcpp_binding_energies and the temperature in K. NA where there is no value.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector rcpp_store_values(SEXP pointer, const std::string &property,
                                      const Rcpp::NumericVector &concentrations,
                                      double temperature,
                                      const Rcpp::IntegerVector &rows,
                                      int threads, double timeout) {
    Store &store = store_of(pointer);
    try {
        const openprimer::Property which =
            openprimer::property_from_name(property);
        const openprimer::ThermoConditions conditions =
            openprimer::thermo_conditions(
                openprimer::r::pcr_conditions(concentrations), temperature);
        openprimer::ThreadPool pool(
            static_cast<unsigned>(threads > 0 ? threads : 1));
        std::vector<std::size_t> index;
        if (rows.size() == 0) {
            index.resize(store.size());
            for (std::size_t i = 0; i < index.size(); ++i) {
                index[i] = i;
            }
        } else {
            index.reserve(static_cast<std::size_t>(rows.size()));
            for (const int row : rows) {
                if (row == NA_INTEGER || row < 1 ||
                    static_cast<std::size_t>(row) > store.size()) {
                    Rcpp::stop("a row of the property store does not exist");
                }
                index.push_back(static_cast<std::size_t>(row - 1));
            }
        }
        const std::vector<double> found = store.values(
            which, conditions, index, pool, openprimer::r::control(timeout));
        Rcpp::NumericVector result(static_cast<R_xlen_t>(found.size()));
        for (std::size_t i = 0; i < found.size(); ++i) {
            result[static_cast<R_xlen_t>(i)] =
                std::isnan(found[i]) ? NA_REAL : found[i];
        }
        return result;
    } catch (const std::invalid_argument &error) {
        Rcpp::stop("%s", error.what());
    }
}

// What the store holds: the numbers of rows and distinct sequences, memory in
// bytes, and a data frame of the columns.
// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_store_info(SEXP pointer) {
    const Store &store = store_of(pointer);
    const auto columns = store.columns();
    const R_xlen_t n = static_cast<R_xlen_t>(columns.size());
    Rcpp::CharacterVector property(n);
    Rcpp::CharacterVector conditions(n);
    Rcpp::NumericVector computed(n);
    Rcpp::NumericVector bytes(n);
    for (R_xlen_t i = 0; i < n; ++i) {
        const auto &column = columns[static_cast<std::size_t>(i)];
        property[i] = std::string(openprimer::property_name(column.property));
        conditions[i] = column.conditions;
        computed[i] = static_cast<double>(column.computed);
        bytes[i] = static_cast<double>(column.bytes);
    }
    Rcpp::NumericVector computations(openprimer::property_count);
    Rcpp::CharacterVector names(openprimer::property_count);
    for (std::size_t p = 0; p < openprimer::property_count; ++p) {
        const auto which = static_cast<openprimer::Property>(p);
        computations[static_cast<R_xlen_t>(p)] =
            static_cast<double>(store.computations(which));
        names[static_cast<R_xlen_t>(p)] =
            std::string(openprimer::property_name(which));
    }
    computations.names() = names;
    return Rcpp::List::create(
        Rcpp::Named("rows") = static_cast<double>(store.size()),
        Rcpp::Named("distinct") = static_cast<double>(store.distinct()),
        Rcpp::Named("memory") = static_cast<double>(store.memory()),
        Rcpp::Named("computations") = computations,
        Rcpp::Named("columns") = Rcpp::DataFrame::create(
            Rcpp::Named("property") = property,
            Rcpp::Named("conditions") = conditions,
            Rcpp::Named("computed") = computed, Rcpp::Named("bytes") = bytes,
            Rcpp::Named("stringsAsFactors") = false));
}

// Tiered evaluation of rows (counted from 1; all rows if empty) against limits:
// properties by name with their minimum and maximum (NA for none). Returns for
// each row the number of the first limit it fails in tier order (counted from
// 1; NA if it passes all), and for each limit the number of rows it was looked
// at. Conditions as for rcpp_store_values.
// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_store_tiered(SEXP pointer, const Rcpp::IntegerVector &rows,
                             const Rcpp::CharacterVector &properties,
                             const Rcpp::NumericVector &minimum,
                             const Rcpp::NumericVector &maximum,
                             const Rcpp::NumericVector &concentrations,
                             double temperature, int threads, double timeout) {
    Store &store = store_of(pointer);
    if (minimum.size() != properties.size() ||
        maximum.size() != properties.size()) {
        Rcpp::stop("every limit needs a minimum and a maximum");
    }
    try {
        std::vector<openprimer::Limit> limits(
            static_cast<std::size_t>(properties.size()));
        for (R_xlen_t k = 0; k < properties.size(); ++k) {
            auto &limit = limits[static_cast<std::size_t>(k)];
            limit.property = openprimer::property_from_name(
                Rcpp::as<std::string>(properties[k]));
            if (!Rcpp::NumericVector::is_na(minimum[k])) {
                limit.min = minimum[k];
            }
            if (!Rcpp::NumericVector::is_na(maximum[k])) {
                limit.max = maximum[k];
            }
        }
        const openprimer::ThermoConditions conditions =
            openprimer::thermo_conditions(
                openprimer::r::pcr_conditions(concentrations), temperature);
        openprimer::ThreadPool pool(
            static_cast<unsigned>(threads > 0 ? threads : 1));
        std::vector<std::size_t> index;
        if (rows.size() == 0) {
            index.resize(store.size());
            for (std::size_t i = 0; i < index.size(); ++i) {
                index[i] = i;
            }
        } else {
            index.reserve(static_cast<std::size_t>(rows.size()));
            for (const int row : rows) {
                if (row == NA_INTEGER || row < 1 ||
                    static_cast<std::size_t>(row) > store.size()) {
                    Rcpp::stop("a row of the property store does not exist");
                }
                index.push_back(static_cast<std::size_t>(row - 1));
            }
        }
        const openprimer::TieredResult found = openprimer::tiered_evaluation(
            store, conditions, index, limits, pool,
            openprimer::r::control(timeout));
        Rcpp::IntegerVector failed(static_cast<R_xlen_t>(found.failed.size()));
        for (std::size_t i = 0; i < found.failed.size(); ++i) {
            failed[static_cast<R_xlen_t>(i)] =
                found.failed[i] < 0 ? NA_INTEGER : found.failed[i] + 1;
        }
        Rcpp::NumericVector evaluated(
            static_cast<R_xlen_t>(found.evaluated.size()));
        for (std::size_t k = 0; k < found.evaluated.size(); ++k) {
            evaluated[static_cast<R_xlen_t>(k)] =
                static_cast<double>(found.evaluated[k]);
        }
        return Rcpp::List::create(Rcpp::Named("failed") = failed,
                                  Rcpp::Named("evaluated") = evaluated);
    } catch (const std::invalid_argument &error) {
        Rcpp::stop("%s", error.what());
    }
}
