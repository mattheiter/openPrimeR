// Binding of the search for the evaluation of primers. The core knows oriented
// templates only; R/coverage_core.R prepares the reverse direction.

#include <Rcpp.h>

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "bind_common.h"
#include "core/coverage.hpp"
#include "core/execution.hpp"
#include "core/sequence.hpp"

// For each primer and template, the best site in the template's allowed region
// and the best one outside it. Regions are positions [begin, end) counted from
// 0; "within" asks for the whole primer in the region, "any" for one position.
// Returns one row per site, with primers and templates counted from 1, as are
// the start and the mismatch positions. The positions of all sites follow each
// other in mismatch_position, count of them in `mismatches` for each site.
// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_binding_sites(const Rcpp::CharacterVector &primers,
                              const Rcpp::CharacterVector &templates,
                              const Rcpp::IntegerVector &region_begin,
                              const Rcpp::IntegerVector &region_end,
                              const std::string &region_definition,
                              int max_mismatches, double max_sites,
                              int threads) {
    const std::vector<std::string> primer_text =
        openprimer::r::strings(primers, "primer");
    const std::vector<std::string> template_text =
        openprimer::r::strings(templates, "template");
    if (static_cast<std::size_t>(region_begin.size()) != template_text.size() ||
        static_cast<std::size_t>(region_end.size()) != template_text.size()) {
        Rcpp::stop("each template needs one allowed region");
    }
    if (max_mismatches < 0) {
        Rcpp::stop("the number of mismatches must not be negative");
    }
    if (region_definition != "within" && region_definition != "any") {
        Rcpp::stop("the region definition must be 'within' or 'any'");
    }

    std::vector<openprimer::Primer> encoded;
    encoded.reserve(primer_text.size());
    for (std::size_t p = 0; p < primer_text.size(); ++p) {
        encoded.emplace_back(
            primer_text[p],
            openprimer::r::label(primers, static_cast<R_xlen_t>(p), "primer"));
    }
    std::vector<openprimer::Template> targets;
    targets.reserve(template_text.size());
    for (std::size_t t = 0; t < template_text.size(); ++t) {
        const auto index = static_cast<R_xlen_t>(t);
        const auto length = static_cast<int>(template_text[t].size());
        // a region may reach past its template; NA leaves it empty
        int begin = region_begin[index];
        int end = region_end[index];
        if (begin == NA_INTEGER || end == NA_INTEGER) {
            begin = 0;
            end = 0;
        }
        begin = std::clamp(begin, 0, length);
        end = std::clamp(end, begin, length);
        targets.emplace_back(template_text[t],
                             openprimer::r::label(templates, index, "template"),
                             openprimer::Region{static_cast<std::size_t>(begin),
                                                static_cast<std::size_t>(end)});
    }
    const openprimer::TemplateSet set(std::move(targets));

    openprimer::SearchRules rules;
    rules.max_mismatches = static_cast<std::size_t>(max_mismatches);
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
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
    return Rcpp::List::create(
        Rcpp::Named("primer") = primer, Rcpp::Named("template") = target,
        Rcpp::Named("start") = start, Rcpp::Named("in_region") = in_region,
        Rcpp::Named("mismatches") = mismatches,
        Rcpp::Named("mismatch_position") = position);
}
