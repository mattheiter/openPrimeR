// Binding of the off-target check of a final primer set. R/off_target.R
// prepares the two strands.

#include <Rcpp.h>

#include <bit>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "bind_common.h"
#include "core/conditions.hpp"
#include "core/execution.hpp"
#include "core/off_target.hpp"

namespace {

// the templates as given and as their reverse complements, prepared once for
// any number of checks
struct Strands {
    openprimer::TemplateSet plus;
    openprimer::TemplateSet minus;
};

} // namespace

// The minus templates are the reverse complements; their regions are counted on
// that strand. The result lives as long as R holds on to it.
// [[Rcpp::export(rng = false)]]
SEXP rcpp_prepare_strands(const Rcpp::CharacterVector &plus,
                          const Rcpp::IntegerVector &plus_begin,
                          const Rcpp::IntegerVector &plus_end,
                          const Rcpp::IntegerVector &minus_begin,
                          const Rcpp::IntegerVector &minus_end, int threads) {
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const openprimer::Control control = openprimer::r::control(R_PosInf);
    openprimer::TemplateSet forward(
        openprimer::r::templates(plus, plus_begin, plus_end, pool), &pool,
        control);
    openprimer::TemplateSet backward(
        openprimer::r::templates(plus, minus_begin, minus_end, pool, true),
        &pool, control);
    return Rcpp::XPtr<Strands>(
        new Strands{std::move(forward), std::move(backward)});
}

// `reverse` says which primers are meant for the minus strand. Sites are
// returned in positions of the plus strand, counted from 1, and products name
// their sites by row. `mismatch_3prime` is the mismatch closest to the 3' end,
// 1 for the last position; the mismatched positions of all sites follow each
// other in mismatch_position, `mismatches` of them for each site. With a
// max_free_energy (kcal/mol at 37 C; NA for none) sites bind by their free
// energy; the concentrations are those of rcpp_binding_energies, or empty for
// the defaults.
// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_off_targets(const Rcpp::CharacterVector &primers,
                            const Rcpp::LogicalVector &reverse, SEXP strands,
                            const std::string &region_definition,
                            int max_mismatches, int max_product_length,
                            int max_product_mismatches, double max_sites,
                            double max_products, bool summarize,
                            double max_free_energy, int stretch_3prime,
                            const Rcpp::NumericVector &concentrations,
                            const Rcpp::IntegerVector &plus_state,
                            const Rcpp::IntegerVector &plus_begin,
                            const Rcpp::IntegerVector &plus_phase,
                            const Rcpp::IntegerVector &minus_state,
                            const Rcpp::IntegerVector &minus_begin,
                            const Rcpp::IntegerVector &minus_phase,
                            int threads) {
    if (max_mismatches < 0 || max_product_length < 0 ||
        max_product_mismatches < 0 || stretch_3prime < 0) {
        Rcpp::stop("mismatches, product length and 3' stretch must not be "
                   "negative");
    }
    if (region_definition != "within" && region_definition != "any") {
        Rcpp::stop("the region definition must be 'within' or 'any'");
    }
    // fails for a pointer that was saved and loaded again
    const Strands &set = *Rcpp::XPtr<Strands>(strands).checked_get();
    const std::vector<openprimer::Primer> encoded =
        openprimer::r::primers(primers);
    std::vector<openprimer::Strand> intended;
    intended.reserve(static_cast<std::size_t>(reverse.size()));
    for (const int value : reverse) {
        intended.push_back(value != 0 ? openprimer::Strand::minus
                                      : openprimer::Strand::plus);
    }

    openprimer::OffTargetRules rules;
    rules.max_mismatches = static_cast<std::size_t>(max_mismatches);
    rules.on_target = region_definition == "within"
                          ? openprimer::RegionRule::within
                          : openprimer::RegionRule::overlap;
    rules.max_product_length = static_cast<std::size_t>(max_product_length);
    rules.max_product_mismatches =
        static_cast<std::size_t>(max_product_mismatches);
    rules.max_sites = static_cast<std::size_t>(max_sites);
    rules.max_products = static_cast<std::size_t>(max_products);
    rules.summarize = summarize;
    rules.coding_plus = openprimer::r::codings(plus_state, plus_begin,
                                               plus_phase, static_cast<R_xlen_t>(set.plus.size()));
    rules.coding_minus = openprimer::r::codings(minus_state, minus_begin,
                                                minus_phase, static_cast<R_xlen_t>(set.plus.size()));
    if (!std::isnan(max_free_energy)) {
        openprimer::EnergyRules energy;
        energy.conditions = openprimer::thermo_conditions(
            concentrations.size() == 0
                ? openprimer::PcrConditions{}
                : openprimer::r::pcr_conditions(concentrations));
        energy.max_free_energy = max_free_energy;
        energy.stretch_3prime = static_cast<std::size_t>(stretch_3prime);
        rules.energy = energy;
    }
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const openprimer::OffTargetReport report = openprimer::check_off_targets(
        encoded, intended, set.plus, set.minus, rules, pool,
        openprimer::r::control(R_PosInf));

    const auto n = static_cast<R_xlen_t>(report.sites.size());
    Rcpp::IntegerVector primer(n);
    Rcpp::IntegerVector target(n);
    Rcpp::CharacterVector strand(n);
    // one string of each, shared by all rows: making one a row is slow
    const Rcpp::CharacterVector names = Rcpp::CharacterVector::create("+", "-");
    const SEXP forward = STRING_ELT(names, 0);
    const SEXP backward = STRING_ELT(names, 1);
    Rcpp::IntegerVector start(n);
    Rcpp::IntegerVector end(n);
    Rcpp::IntegerVector mismatches(n);
    Rcpp::IntegerVector mismatch_3prime(n);
    Rcpp::LogicalVector on_target(n);
    Rcpp::LogicalVector in_product(n);
    Rcpp::LogicalVector wrong_length(n);
    Rcpp::LogicalVector binds(n);
    Rcpp::LogicalVector keeps_amino_acids(n);
    Rcpp::NumericVector free_energy(n);
    R_xlen_t total = 0;
    for (R_xlen_t i = 0; i < n; ++i) {
        const auto &site = report.sites[static_cast<std::size_t>(i)];
        primer[i] = static_cast<int>(site.primer) + 1;
        target[i] = static_cast<int>(site.template_index) + 1;
        SET_STRING_ELT(strand, i,
                       site.strand == openprimer::Strand::plus ? forward
                                                               : backward);
        start[i] = static_cast<int>(site.begin) + 1;
        end[i] = static_cast<int>(site.end);
        mismatches[i] = std::popcount(site.mismatches);
        mismatch_3prime[i] = site.mismatches == 0
                                 ? NA_INTEGER
                                 : static_cast<int>(site.end - site.begin) -
                                       std::bit_width(site.mismatches) + 1;
        on_target[i] = site.on_target;
        in_product[i] = site.in_product;
        wrong_length[i] = site.wrong_length;
        binds[i] = site.binds;
        keeps_amino_acids[i] = site.keeps_amino_acids;
        free_energy[i] = site.free_energy.value_or(NA_REAL);
        total += mismatches[i];
    }
    Rcpp::IntegerVector position(total);
    R_xlen_t at = 0;
    for (const auto &site : report.sites) {
        for (std::uint64_t left = site.mismatches; left != 0;
             left &= left - 1) {
            position[at++] = std::countr_zero(left) + 1;
        }
    }
    const auto m = static_cast<R_xlen_t>(report.products.size());
    Rcpp::IntegerVector plus_site(m);
    Rcpp::IntegerVector minus_site(m);
    Rcpp::IntegerVector length(m);
    Rcpp::IntegerVector together(m);
    Rcpp::NumericVector weaker(m);
    for (R_xlen_t i = 0; i < m; ++i) {
        const auto &product = report.products[static_cast<std::size_t>(i)];
        plus_site[i] = static_cast<int>(product.plus_site) + 1;
        minus_site[i] = static_cast<int>(product.minus_site) + 1;
        length[i] = static_cast<int>(product.length);
        together[i] = static_cast<int>(product.mismatches);
        weaker[i] = product.free_energy.value_or(NA_REAL);
    }
    // the counts that are not zero
    std::vector<int> counted_primer;
    std::vector<int> counted_mismatches;
    std::vector<int> counted_on_target;
    std::vector<double> count;
    for (std::size_t p = 0; p < encoded.size(); ++p) {
        for (std::size_t k = 0; k < report.count_width; ++k) {
            for (const bool hit : {true, false}) {
                if (const std::uint64_t found = report.count(p, k, hit)) {
                    counted_primer.push_back(static_cast<int>(p) + 1);
                    counted_mismatches.push_back(static_cast<int>(k));
                    counted_on_target.push_back(hit ? 1 : 0);
                    count.push_back(static_cast<double>(found));
                }
            }
        }
    }
    Rcpp::List result = Rcpp::List::create(
        Rcpp::Named("sites") = Rcpp::DataFrame::create(
            Rcpp::Named("primer") = primer, Rcpp::Named("template") = target,
            Rcpp::Named("strand") = strand, Rcpp::Named("start") = start,
            Rcpp::Named("end") = end, Rcpp::Named("mismatches") = mismatches,
            Rcpp::Named("mismatch_3prime") = mismatch_3prime,
            Rcpp::Named("on_target") = on_target,
            Rcpp::Named("in_product") = in_product,
            Rcpp::Named("wrong_length") = wrong_length,
            Rcpp::Named("binds") = binds,
            Rcpp::Named("keeps_amino_acids") = keeps_amino_acids,
            Rcpp::Named("free_energy") = free_energy,
            Rcpp::Named("stringsAsFactors") = false),
        Rcpp::Named("products") =
            Rcpp::DataFrame::create(Rcpp::Named("plus_site") = plus_site,
                                    Rcpp::Named("minus_site") = minus_site,
                                    Rcpp::Named("length") = length,
                                    Rcpp::Named("mismatches") = together,
                                    Rcpp::Named("free_energy") = weaker),
        Rcpp::Named("product_count") =
            static_cast<double>(report.product_count));
    result["mismatch_position"] = position;
    result["counts"] = Rcpp::DataFrame::create(
        Rcpp::Named("primer") = counted_primer,
        Rcpp::Named("mismatches") = counted_mismatches,
        Rcpp::Named("on_target") = Rcpp::LogicalVector(
            counted_on_target.begin(), counted_on_target.end()),
        Rcpp::Named("count") = count);
    result["summarized"] = report.summarized;
    return result;
}
