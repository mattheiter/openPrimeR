// Binding of the string constraints. The R side is in R/core.R.

#include <Rcpp.h>

#include <string>
#include <vector>

#include "bind_common.hpp"
#include "core/execution.hpp"
#include "core/string_properties.hpp"

// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_string_properties(const Rcpp::CharacterVector &sequences,
                                  int threads) {
    const std::vector<std::string> input =
        openprimer::r::strings(sequences, "sequence");
    std::vector<std::string> labels;
    labels.reserve(input.size());
    for (R_xlen_t i = 0; i < sequences.size(); ++i) {
        labels.push_back(openprimer::r::label(sequences, i, "sequence"));
    }
    std::vector<openprimer::StringProperties> results(input.size());
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    constexpr std::size_t chunk = 1024;
    pool.parallel_for(
        input.size(), chunk,
        [&](const openprimer::Chunk &part) {
            for (std::size_t i = part.begin; i < part.end; ++i) {
                results[i] = openprimer::string_properties(input[i], labels[i]);
            }
        },
        openprimer::r::control(R_PosInf));

    const R_xlen_t n = sequences.size();
    Rcpp::NumericVector length(n);
    Rcpp::NumericVector gc_clamp(n);
    Rcpp::NumericVector gc_ratio(n);
    Rcpp::NumericVector runs(n);
    Rcpp::NumericVector repeats(n);
    for (R_xlen_t i = 0; i < n; ++i) {
        const auto &result = results[static_cast<std::size_t>(i)];
        length[i] = static_cast<double>(result.length);
        gc_clamp[i] = static_cast<double>(result.gc_clamp);
        gc_ratio[i] = result.gc_ratio;
        runs[i] = static_cast<double>(result.runs);
        repeats[i] = static_cast<double>(result.repeats);
    }
    return Rcpp::List::create(
        Rcpp::Named("length") = length, Rcpp::Named("gc_clamp") = gc_clamp,
        Rcpp::Named("gc_ratio") = gc_ratio, Rcpp::Named("runs") = runs,
        Rcpp::Named("repeats") = repeats);
}
