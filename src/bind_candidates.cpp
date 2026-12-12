// Binding of the candidate enumeration, clustering and merging. The R side is
// in R/candidates.R.

#include <Rcpp.h>

#include <algorithm>
#include <limits>
#include <string>
#include <vector>

#include "bind_common.h"
#include "core/candidates.hpp"
#include "core/clusters.hpp"
#include "core/execution.hpp"
#include "core/merging.hpp"
#include "core/search.hpp"
#include "core/window_index.hpp"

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

// NA: the whole template; the region of R counts from 0 here
std::vector<openprimer::Region>
regions_of(const std::vector<std::string> &texts,
           const Rcpp::IntegerVector &begin, const Rcpp::IntegerVector &end) {
    if (begin.size() != static_cast<R_xlen_t>(texts.size()) ||
        end.size() != static_cast<R_xlen_t>(texts.size())) {
        Rcpp::stop("There must be one region per template.");
    }
    std::vector<openprimer::Region> regions;
    regions.reserve(texts.size());
    for (std::size_t i = 0; i < texts.size(); ++i) {
        openprimer::Region region{0, texts[i].size()};
        const auto k = static_cast<R_xlen_t>(i);
        if (begin[k] != NA_INTEGER && end[k] != NA_INTEGER) {
            // a region may reach past its template or be empty: clamp it
            const std::size_t length = texts[i].size();
            region.begin = std::min(
                length, static_cast<std::size_t>(std::max(0, begin[k])));
            region.end =
                std::clamp(static_cast<std::size_t>(std::max(0, end[k])),
                           region.begin, length);
        }
        regions.push_back(region);
    }
    return regions;
}

Rcpp::List windows_list(const openprimer::CandidateSet &set) {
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

openprimer::EnumerationOptions options_of(int min_length, int max_length,
                                          bool overlap, double max_degeneracy) {
    if (min_length < 1 || max_length < min_length) {
        Rcpp::stop("The primer lengths must be positive, smallest first.");
    }
    openprimer::EnumerationOptions options;
    options.min_length = static_cast<std::size_t>(min_length);
    options.max_length = static_cast<std::size_t>(max_length);
    options.rule = overlap ? openprimer::RegionRule::overlap
                           : openprimer::RegionRule::within;
    options.max_degeneracy =
        openprimer::r::count_argument(max_degeneracy, "max_degeneracy");
    return options;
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
    if (limits.size() != 8) {
        Rcpp::stop("The limits need eight values: min and max of gc_ratio, "
                   "gc_clamp, runs and repeats.");
    }
    const std::vector<std::string> texts =
        openprimer::r::strings(sequences, "sequence");
    const auto regions = regions_of(texts, region_begin, region_end);
    std::vector<openprimer::CandidateTemplate> templates;
    templates.reserve(texts.size());
    for (std::size_t i = 0; i < texts.size(); ++i) {
        templates.push_back({texts[i], regions[i]});
    }
    openprimer::EnumerationOptions options =
        options_of(min_length, max_length, overlap, max_degeneracy);
    options.limits.gc_ratio = range(limits, 0);
    options.limits.gc_clamp = range(limits, 1);
    options.limits.runs = range(limits, 2);
    options.limits.repeats = range(limits, 3);

    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const openprimer::CandidateSet set = openprimer::enumerate_candidates(
        templates, options, pool, openprimer::r::control(timeout));
    return windows_list(set);
}

// The windows, and the consensus candidates of their clusters that cover more
// templates than their leaders (ticket E6-08): per length, an index of the
// windows, leader clusters within `mismatches`, and the search of the core
// with the same mismatches and the last base required to judge the merges.
// [[Rcpp::export(rng = false)]]
SEXP rcpp_initial_candidates(SEXP sequences_sexp, SEXP region_begin_sexp,
                             SEXP region_end_sexp, int min_length,
                             int max_length, bool overlap,
                             double max_degeneracy, int mismatches,
                             double min_base_share, int single_3prime,
                             int threads, double timeout) {
    const Rcpp::CharacterVector sequences(sequences_sexp);
    const Rcpp::IntegerVector region_begin(region_begin_sexp);
    const Rcpp::IntegerVector region_end(region_end_sexp);
    const std::vector<std::string> texts =
        openprimer::r::strings(sequences, "sequence");
    const auto regions = regions_of(texts, region_begin, region_end);
    std::vector<openprimer::CandidateTemplate> templates;
    templates.reserve(texts.size());
    for (std::size_t i = 0; i < texts.size(); ++i) {
        templates.push_back({texts[i], regions[i]});
    }
    const openprimer::EnumerationOptions options =
        options_of(min_length, max_length, overlap, max_degeneracy);
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const openprimer::Control control = openprimer::r::control(timeout);
    const openprimer::CandidateSet set =
        openprimer::enumerate_candidates(templates, options, pool, control);

    std::vector<std::string> merged_sequence;
    std::vector<int> merged_template;
    std::vector<int> merged_position;
    std::vector<int> merged_members;
    std::vector<double> merged_added;
    std::vector<int> merged_covered;
    if (mismatches >= 0 && set.size() > 0) {
        std::vector<openprimer::Template> oriented;
        oriented.reserve(texts.size());
        for (std::size_t i = 0; i < texts.size(); ++i) {
            oriented.emplace_back(texts[i], "template " + std::to_string(i + 1),
                                  regions[i]);
        }
        const openprimer::TemplateSet template_set(std::move(oriented), &pool,
                                                   control);
        openprimer::MergeOptions merge;
        merge.rules.max_mismatches = static_cast<std::size_t>(mismatches);
        merge.rules.required_3prime = 1;
        merge.rules.region = options.rule;
        openprimer::ClusterOptions cluster;
        cluster.max_mismatches = static_cast<std::size_t>(mismatches);
        cluster.min_base_share = min_base_share;
        cluster.max_degeneracy = options.max_degeneracy;
        cluster.single_3prime = static_cast<std::size_t>(single_3prime);
        for (std::size_t length = options.min_length;
             length <= options.max_length; ++length) {
            if (length < static_cast<std::size_t>(mismatches) + 1) {
                continue;
            }
            const openprimer::WindowIndex index(
                set, length, static_cast<std::size_t>(mismatches), pool,
                control);
            if (index.size() < 2) {
                continue;
            }
            const openprimer::ClusterSet clusters =
                openprimer::cluster_windows(set, index, cluster, pool, control);
            const openprimer::MergeResult result =
                openprimer::merge_by_coverage(set, clusters, template_set,
                                              merge, pool, control);
            for (std::size_t i = 0; i < clusters.size(); ++i) {
                if (result.keep[i] == 0) {
                    continue;
                }
                merged_sequence.push_back(clusters.sequence(i));
                merged_template.push_back(
                    static_cast<int>(set.first_template(clusters.leader(i))) +
                    1);
                merged_position.push_back(
                    static_cast<int>(set.first_position(clusters.leader(i))) +
                    1);
                merged_members.push_back(static_cast<int>(clusters.members(i)));
                merged_added.push_back(
                    static_cast<double>(clusters.added_variants(i)));
                merged_covered.push_back(static_cast<int>(result.covered[i]));
            }
        }
    }
    return Rcpp::List::create(
        Rcpp::Named("windows") = windows_list(set),
        Rcpp::Named("merged") = Rcpp::List::create(
            Rcpp::Named("sequence") = Rcpp::wrap(merged_sequence),
            Rcpp::Named("template") = Rcpp::wrap(merged_template),
            Rcpp::Named("position") = Rcpp::wrap(merged_position),
            Rcpp::Named("members") = Rcpp::wrap(merged_members),
            Rcpp::Named("added_variants") = Rcpp::wrap(merged_added),
            Rcpp::Named("covered") = Rcpp::wrap(merged_covered)));
}
