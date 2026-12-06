// Binding of the candidate enumeration. The R side is in R/candidates.R.

#include <Rcpp.h>

#include <limits>
#include <string>
#include <vector>

#include "bind_common.h"
#include "core/candidates.hpp"
#include "core/execution.hpp"

namespace {

openprimer::PropertyRange range(const Rcpp::NumericVector &limits, int index) {
    openprimer::PropertyRange result;
    const double low = limits[2 * index];
    const double high = limits[2 * index + 1];
    if (!ISNAN(low)) {
        result.min = low;
    }
    if (!ISNAN(high)) {
        result.max = high;
    }
    return result;
}

} // namespace

// [[Rcpp::export(rng = false)]]
SEXP rcpp_enumerate_candidates(SEXP sequences_sexp, SEXP region_begin_sexp,
                               SEXP region_end_sexp, int min_length,
                               int max_length, bool overlap,
                               double max_degeneracy, SEXP limits_sexp,
                               int threads, double timeout) {
    const Rcpp::CharacterVector sequences(sequences_sexp);
    const Rcpp::IntegerVector region_begin(region_begin_sexp);
    const Rcpp::IntegerVector region_end(region_end_sexp);
    const Rcpp::NumericVector limits(limits_sexp);
    if (region_begin.size() != sequences.size() ||
        region_end.size() != sequences.size()) {
        Rcpp::stop("There must be one region per template.");
    }
    if (limits.size() != 8) {
        Rcpp::stop("The limits need eight values: min and max of gc_ratio, "
                   "gc_clamp, runs and repeats.");
    }
    if (min_length < 1 || max_length < min_length) {
        Rcpp::stop("The primer lengths must be positive, smallest first.");
    }
    const std::vector<std::string> texts =
        openprimer::r::strings(sequences, "sequence");
    std::vector<openprimer::CandidateTemplate> templates;
    templates.reserve(texts.size());
    for (std::size_t i = 0; i < texts.size(); ++i) {
        // NA: the whole template; the region of R counts from 0 here
        openprimer::Region region{0, texts[i].size()};
        if (region_begin[i] != NA_INTEGER && region_end[i] != NA_INTEGER) {
            region.begin =
                static_cast<std::size_t>(std::max(0, region_begin[i]));
            region.end = static_cast<std::size_t>(std::max(0, region_end[i]));
        }
        templates.push_back({texts[i], region});
    }
    openprimer::EnumerationOptions options;
    options.min_length = static_cast<std::size_t>(min_length);
    options.max_length = static_cast<std::size_t>(max_length);
    options.rule = overlap ? openprimer::RegionRule::overlap
                           : openprimer::RegionRule::within;
    options.max_degeneracy = static_cast<std::uint64_t>(max_degeneracy);
    options.limits.gc_ratio = range(limits, 0);
    options.limits.gc_clamp = range(limits, 1);
    options.limits.runs = range(limits, 2);
    options.limits.repeats = range(limits, 3);

    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const openprimer::CandidateSet set = openprimer::enumerate_candidates(
        templates, options, pool, openprimer::r::control(timeout));

    const R_xlen_t n = static_cast<R_xlen_t>(set.size());
    Rcpp::CharacterVector found(n);
    Rcpp::IntegerVector first_template(n);
    Rcpp::IntegerVector first_position(n);
    Rcpp::IntegerVector template_count(n);
    for (R_xlen_t i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        found[i] = set.sequence(k);
        first_template[i] = static_cast<int>(set.first_template(k)) + 1;
        first_position[i] = static_cast<int>(set.first_position(k)) + 1;
        template_count[i] = static_cast<int>(set.template_count(k));
    }
    return Rcpp::List::create(
        Rcpp::Named("sequence") = found,
        Rcpp::Named("template") = first_template,
        Rcpp::Named("position") = first_position,
        Rcpp::Named("template_count") = template_count,
        Rcpp::Named("windows") = static_cast<double>(set.windows()),
        Rcpp::Named("distinct") = static_cast<double>(set.distinct()));
}
