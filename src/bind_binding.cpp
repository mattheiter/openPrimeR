// Binding of the search for the evaluation of primers. The core knows oriented
// templates only; R/coverage_core.R prepares the reverse direction.

#include <Rcpp.h>

#include <bit>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "bind_common.h"
#include "core/coding.hpp"
#include "core/coverage.hpp"
#include "core/execution.hpp"
#include "core/sequence.hpp"

namespace {

// the coding of every template, or none if the vectors are empty
std::vector<openprimer::Coding> codings(const Rcpp::IntegerVector &state,
                                        const Rcpp::IntegerVector &begin,
                                        const Rcpp::IntegerVector &phase,
                                        R_xlen_t templates) {
    if (state.size() == 0) {
        return {};
    }
    if (state.size() != templates || begin.size() != templates ||
        phase.size() != templates) {
        Rcpp::stop("the coding has to be given for every template");
    }
    std::vector<openprimer::Coding> result(static_cast<std::size_t>(templates));
    for (R_xlen_t t = 0; t < templates; ++t) {
        if (state[t] < 0 || state[t] > 2 || begin[t] < 0 || phase[t] < 0 ||
            phase[t] > 2) {
            Rcpp::stop("invalid coding of template %d",
                       static_cast<int>(t) + 1);
        }
        result[static_cast<std::size_t>(t)] = {
            static_cast<openprimer::CodingState>(state[t]),
            static_cast<std::size_t>(begin[t]),
            static_cast<std::uint8_t>(phase[t])};
    }
    return result;
}

} // namespace

// The only reading frame, 0 to 2, in which a sequence has no stop codon; NA if
// there is none or more than one.
// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector rcpp_reading_frames(const Rcpp::CharacterVector &sequences,
                                        int threads) {
    const std::vector<std::string> texts =
        openprimer::r::strings(sequences, "template");
    // R's strings are read before the threads start
    std::vector<std::string> names(texts.size());
    for (std::size_t i = 0; i < names.size(); ++i) {
        names[i] = openprimer::r::label(sequences, static_cast<R_xlen_t>(i),
                                        "template");
    }
    std::vector<int> frames(texts.size(), -1);
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    pool.parallel_for(
        texts.size(), 16,
        [&](const openprimer::Chunk &part) {
            for (std::size_t i = part.begin; i < part.end; ++i) {
                const std::vector<openprimer::BaseMask> codes =
                    openprimer::base_masks(texts[i], names[i]);
                if (const auto frame = openprimer::detect_frame(codes)) {
                    frames[i] = *frame;
                }
            }
        },
        openprimer::r::control(R_PosInf));
    Rcpp::IntegerVector result(sequences.size(), NA_INTEGER);
    for (std::size_t i = 0; i < frames.size(); ++i) {
        if (frames[i] >= 0) {
            result[static_cast<R_xlen_t>(i)] = frames[i];
        }
    }
    return result;
}

// For each primer and template, the best site in the template's allowed region
// and the best one outside it. Regions are positions [begin, end) counted from
// 0; "within" asks for the whole primer in the region, "any" for one position.
// With `reverse` the primers are searched on the reverse complements, and the
// regions and positions are counted on those. Returns one row per site, with
// primers and templates counted from 1, as are the start and the mismatch
// positions. The positions of all sites follow each other in mismatch_position,
// count of them in `mismatches` for each site. With a coding of the templates
// (see R/coding.R; empty vectors for none), a mismatched site in the region
// only counts if it keeps the amino acids.
// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_binding_sites(const Rcpp::CharacterVector &primers,
                              const Rcpp::CharacterVector &templates,
                              const Rcpp::IntegerVector &region_begin,
                              const Rcpp::IntegerVector &region_end,
                              const std::string &region_definition,
                              int max_mismatches, double max_sites, int threads,
                              bool reverse, bool format_positions,
                              const Rcpp::IntegerVector &coding_state,
                              const Rcpp::IntegerVector &coding_begin,
                              const Rcpp::IntegerVector &coding_phase) {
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
    const openprimer::RegionRule definition =
        region_definition == "within" ? openprimer::RegionRule::within
                                      : openprimer::RegionRule::overlap;
    const std::vector<openprimer::Coding> coding =
        codings(coding_state, coding_begin, coding_phase, templates.size());
    openprimer::SiteFilter filter;
    if (!coding.empty()) {
        // the product of a site outside the region is not the protein's concern
        filter = [&](unsigned, const openprimer::Match &match) {
            if (match.mismatches == 0) {
                return true;
            }
            const openprimer::Template &target = set[match.template_index];
            const openprimer::Primer &primer = encoded[match.primer];
            const openprimer::Region starts = openprimer::start_range(
                target.length(), target.allowed(), primer.length(), definition);
            return match.start < starts.begin || match.start >= starts.end ||
                   openprimer::keeps_amino_acids(target, primer, match,
                                                 coding[match.template_index],
                                                 reverse);
        };
    }
    const std::vector<openprimer::PlacedSite> sites =
        openprimer::find_best_by_region(encoded, set, rules, definition, pool,
                                        static_cast<std::size_t>(max_sites),
                                        filter,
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
