// Binding of the off-target check of a final primer set. R/off_target.R
// prepares the two strands.

#include <Rcpp.h>

#include <bit>
#include <cstddef>
#include <string>
#include <vector>

#include "bind_common.h"
#include "core/execution.hpp"
#include "core/off_target.hpp"

// `reverse` says which primers are meant for the minus strand. The minus
// templates are the reverse complements, with their regions counted on that
// strand. Sites are returned in positions of the plus strand, counted from 1,
// and products name their sites by row.
// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_off_targets(
    const Rcpp::CharacterVector &primers, const Rcpp::LogicalVector &reverse,
    const Rcpp::CharacterVector &plus, const Rcpp::IntegerVector &plus_begin,
    const Rcpp::IntegerVector &plus_end, const Rcpp::CharacterVector &minus,
    const Rcpp::IntegerVector &minus_begin,
    const Rcpp::IntegerVector &minus_end, const std::string &region_definition,
    int max_mismatches, int max_product_length, double max_sites,
    double max_products, int threads) {
    if (max_mismatches < 0 || max_product_length < 0) {
        Rcpp::stop("mismatches and product length must not be negative");
    }
    if (region_definition != "within" && region_definition != "any") {
        Rcpp::stop("the region definition must be 'within' or 'any'");
    }
    const std::vector<openprimer::Primer> encoded =
        openprimer::r::primers(primers);
    std::vector<openprimer::Strand> intended;
    intended.reserve(static_cast<std::size_t>(reverse.size()));
    for (const int value : reverse) {
        intended.push_back(value != 0 ? openprimer::Strand::minus
                                      : openprimer::Strand::plus);
    }
    const openprimer::TemplateSet plus_set(
        openprimer::r::templates(plus, plus_begin, plus_end));
    const openprimer::TemplateSet minus_set(
        openprimer::r::templates(minus, minus_begin, minus_end));

    openprimer::OffTargetRules rules;
    rules.max_mismatches = static_cast<std::size_t>(max_mismatches);
    rules.on_target = region_definition == "within"
                          ? openprimer::RegionRule::within
                          : openprimer::RegionRule::overlap;
    rules.max_product_length = static_cast<std::size_t>(max_product_length);
    rules.max_sites = static_cast<std::size_t>(max_sites);
    rules.max_products = static_cast<std::size_t>(max_products);
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const openprimer::OffTargetReport report = openprimer::check_off_targets(
        encoded, intended, plus_set, minus_set, rules, pool,
        openprimer::r::control(R_PosInf));

    const auto n = static_cast<R_xlen_t>(report.sites.size());
    Rcpp::IntegerVector primer(n);
    Rcpp::IntegerVector target(n);
    Rcpp::CharacterVector strand(n);
    Rcpp::IntegerVector start(n);
    Rcpp::IntegerVector end(n);
    Rcpp::IntegerVector mismatches(n);
    Rcpp::LogicalVector on_target(n);
    Rcpp::LogicalVector in_product(n);
    Rcpp::LogicalVector wrong_length(n);
    for (R_xlen_t i = 0; i < n; ++i) {
        const auto &site = report.sites[static_cast<std::size_t>(i)];
        primer[i] = static_cast<int>(site.primer) + 1;
        target[i] = static_cast<int>(site.template_index) + 1;
        strand[i] = site.strand == openprimer::Strand::plus ? "+" : "-";
        start[i] = static_cast<int>(site.begin) + 1;
        end[i] = static_cast<int>(site.end);
        mismatches[i] = std::popcount(site.mismatches);
        on_target[i] = site.on_target;
        in_product[i] = site.in_product;
        wrong_length[i] = site.wrong_length;
    }
    const auto m = static_cast<R_xlen_t>(report.products.size());
    Rcpp::IntegerVector plus_site(m);
    Rcpp::IntegerVector minus_site(m);
    Rcpp::IntegerVector length(m);
    Rcpp::IntegerVector together(m);
    for (R_xlen_t i = 0; i < m; ++i) {
        const auto &product = report.products[static_cast<std::size_t>(i)];
        plus_site[i] = static_cast<int>(product.plus_site) + 1;
        minus_site[i] = static_cast<int>(product.minus_site) + 1;
        length[i] = static_cast<int>(product.length);
        together[i] = static_cast<int>(product.mismatches);
    }
    return Rcpp::List::create(
        Rcpp::Named("sites") = Rcpp::DataFrame::create(
            Rcpp::Named("primer") = primer, Rcpp::Named("template") = target,
            Rcpp::Named("strand") = strand, Rcpp::Named("start") = start,
            Rcpp::Named("end") = end, Rcpp::Named("mismatches") = mismatches,
            Rcpp::Named("on_target") = on_target,
            Rcpp::Named("in_product") = in_product,
            Rcpp::Named("wrong_length") = wrong_length,
            Rcpp::Named("stringsAsFactors") = false),
        Rcpp::Named("products") =
            Rcpp::DataFrame::create(Rcpp::Named("plus_site") = plus_site,
                                    Rcpp::Named("minus_site") = minus_site,
                                    Rcpp::Named("length") = length,
                                    Rcpp::Named("mismatches") = together),
        Rcpp::Named("product_count") =
            static_cast<double>(report.product_count));
}
