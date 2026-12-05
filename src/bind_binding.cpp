// Binding of the search for the evaluation of primers. The core knows oriented
// templates only; R/coverage_core.R prepares the reverse direction.

#include <Rcpp.h>

#include <bit>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "bind_common.h"
#include "core/coverage.hpp"
#include "core/execution.hpp"
#include "core/sequence.hpp"

// For each primer and template, the best site in the template's allowed region
// and the best one outside it. Regions are positions [begin, end) counted from
// 0; "within" asks for the whole primer in the region, "any" for one position.
// With `reverse` the primers are searched on the reverse complements, and the
// regions and positions are counted on those. Returns one row per site, with
// primers and templates counted from 1, as are the start and the mismatch
// positions. The positions of all sites follow each other in mismatch_position,
// count of them in `mismatches` for each site.
// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_binding_sites(const Rcpp::CharacterVector &primers,
                              const Rcpp::CharacterVector &templates,
                              const Rcpp::IntegerVector &region_begin,
                              const Rcpp::IntegerVector &region_end,
                              const std::string &region_definition,
                              int max_mismatches, double max_sites, int threads,
                              bool reverse, bool format_positions) {
    if (max_mismatches < 0) {
        Rcpp::stop("the number of mismatches must not be negative");
    }
    if (region_definition != "within" && region_definition != "any") {
        Rcpp::stop("the region definition must be 'within' or 'any'");
    }

    const std::vector<openprimer::Primer> encoded =
        openprimer::r::primers(primers);
    openprimer::SearchRules rules;
    rules.max_mismatches = static_cast<std::size_t>(max_mismatches);
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const openprimer::TemplateSet set(
        openprimer::r::templates(templates, region_begin, region_end, pool,
                                 reverse),
        &pool, openprimer::r::control(R_PosInf));
    const std::vector<openprimer::PlacedSite> sites =
        openprimer::find_best_by_region(
            encoded, set, rules,
            region_definition == "within" ? openprimer::RegionRule::within
                                          : openprimer::RegionRule::overlap,
            pool, static_cast<std::size_t>(max_sites), {},
            openprimer::r::control(R_PosInf));

    const auto n = static_cast<R_xlen_t>(sites.size());
    Rcpp::IntegerVector primer(n);
    Rcpp::IntegerVector target(n);
    Rcpp::IntegerVector start(n);
    Rcpp::LogicalVector in_region(n);
    Rcpp::IntegerVector mismatches(n);
    R_xlen_t total = 0;
    for (R_xlen_t i = 0; i < n; ++i) {
        const auto &site = sites[static_cast<std::size_t>(i)];
        primer[i] = static_cast<int>(site.match.primer) + 1;
        target[i] = static_cast<int>(site.match.template_index) + 1;
        start[i] = static_cast<int>(site.match.start) + 1;
        in_region[i] = site.in_region;
        mismatches[i] = std::popcount(site.match.mismatches);
        total += mismatches[i];
    }
    Rcpp::IntegerVector position(total);
    R_xlen_t at = 0;
    for (const auto &site : sites) {
        for (std::uint64_t left = site.match.mismatches; left != 0;
             left &= left - 1) {
            position[at++] = std::countr_zero(left) + 1;
        }
    }
    // the positions of each site as "(3,17)": far faster to write here than in
    // R
    Rcpp::CharacterVector written(format_positions ? n : 0);
    std::string text;
    for (R_xlen_t i = 0; i < written.size(); ++i) {
        text = "(";
        for (std::uint64_t left =
                 sites[static_cast<std::size_t>(i)].match.mismatches;
             left != 0; left &= left - 1) {
            if (text.size() > 1) {
                text += ',';
            }
            text += std::to_string(std::countr_zero(left) + 1);
        }
        text += ')';
        SET_STRING_ELT(
            written, i,
            Rf_mkCharLen(text.data(), static_cast<int>(text.size())));
    }
    Rcpp::List result = Rcpp::List::create(
        Rcpp::Named("primer") = primer, Rcpp::Named("template") = target,
        Rcpp::Named("start") = start, Rcpp::Named("in_region") = in_region,
        Rcpp::Named("mismatches") = mismatches,
        Rcpp::Named("mismatch_position") = position);
    result["positions"] = written;
    return result;
}
