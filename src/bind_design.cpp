// Binding of the design engine: selection of primers from a coverage.

#include <Rcpp.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "bind_common.h"
#include "core/coverage.hpp"
#include "core/execution.hpp"
#include "core/greedy.hpp"

// Greedy selection (core/greedy.hpp). `covered` lists, for each candidate, the
// templates it covers, counted from 1; `quality` the binding qualities of
// those events in the same order (a list of empty vectors if beta is 0).
// `allowed` marks the candidates that pass the hard gates, `factor` is their
// weight exp(-lambda * P). Returns the picked candidates (from 1) with their
// gains and the number of templates they newly covered, the stopping reason and
// which templates stay uncovered.
// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_greedy_select(const Rcpp::List &covered,
                              const Rcpp::List &quality, int templates,
                              const Rcpp::NumericVector &factor,
                              const Rcpp::LogicalVector &allowed, double beta,
                              double required, double max_primers,
                              bool exhaustive, int threads, double timeout) {
    const auto primers = static_cast<std::size_t>(covered.size());
    if (templates < 0) {
        Rcpp::stop("the number of templates must not be negative");
    }
    const auto n = static_cast<std::size_t>(templates);
    if (static_cast<std::size_t>(factor.size()) != primers ||
        static_cast<std::size_t>(allowed.size()) != primers) {
        Rcpp::stop("every candidate needs a weight and a gate decision");
    }
    openprimer::CoverageMatrix coverage(primers, n, std::size_t{1} << 31);
    std::vector<std::vector<double>> weights(beta > 0 ? primers : 0);
    std::vector<std::vector<int>> indices(primers);
    for (std::size_t p = 0; p < primers; ++p) {
        const Rcpp::IntegerVector row = covered[static_cast<R_xlen_t>(p)];
        indices[p].assign(row.begin(), row.end());
        for (const int t : row) {
            if (t == NA_INTEGER || t < 1 || t > templates) {
                Rcpp::stop("candidate %d covers a template that does not exist",
                           static_cast<int>(p) + 1);
            }
            coverage.set(p, static_cast<std::size_t>(t) - 1);
        }
        if (beta > 0) {
            const Rcpp::NumericVector q = quality[static_cast<R_xlen_t>(p)];
            if (q.size() != row.size()) {
                Rcpp::stop("candidate %d needs a quality for each event",
                           static_cast<int>(p) + 1);
            }
            weights[p].assign(q.begin(), q.end());
        }
    }
    std::vector<std::uint8_t> gate(primers);
    for (std::size_t p = 0; p < primers; ++p) {
        gate[p] = allowed[static_cast<R_xlen_t>(p)] == TRUE ? 1 : 0;
    }
    const std::vector<double> weight(factor.begin(), factor.end());
    openprimer::QualityFn lookup;
    if (beta > 0) {
        lookup = [&](std::size_t p, std::size_t t) {
            const auto &row = indices[p];
            const auto it = std::lower_bound(row.begin(), row.end(),
                                             static_cast<int>(t) + 1);
            if (it == row.end() || *it != static_cast<int>(t) + 1) {
                return 0.0;
            }
            return weights[p][static_cast<std::size_t>(it - row.begin())];
        };
    }
    openprimer::GreedyOptions options;
    options.beta = beta;
    options.required = required;
    options.max_primers =
        max_primers > 0 ? static_cast<std::size_t>(max_primers) : 0;
    options.exhaustive = exhaustive;
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const openprimer::GreedyResult result =
        openprimer::greedy_select(coverage, weight, gate, lookup, options, pool,
                                  openprimer::r::control(timeout));
    const auto count = static_cast<R_xlen_t>(result.picks.size());
    Rcpp::IntegerVector primer(count);
    Rcpp::NumericVector gain(count);
    Rcpp::IntegerVector added(count);
    for (R_xlen_t i = 0; i < count; ++i) {
        const auto &pick = result.picks[static_cast<std::size_t>(i)];
        primer[i] = static_cast<int>(pick.primer) + 1;
        gain[i] = pick.gain;
        added[i] = static_cast<int>(pick.new_templates);
    }
    const char *reasons[] = {"complete", "target", "max_primers",
                             "interrupted"};
    return Rcpp::List::create(
        Rcpp::Named("primer") = primer, Rcpp::Named("gain") = gain,
        Rcpp::Named("new_templates") = added,
        Rcpp::Named("stop") = reasons[static_cast<int>(result.stop)],
        Rcpp::Named("coverable") = static_cast<int>(result.coverable),
        Rcpp::Named("covered") =
            Rcpp::LogicalVector(result.covered.begin(), result.covered.end()),
        Rcpp::Named("evaluations") = static_cast<double>(result.evaluations));
}
