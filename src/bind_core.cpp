// Bindings of the core's basics. R wrappers with argument checks are in
// R/core.R.

#include <Rcpp.h>

#include <chrono>
#include <string>
#include <thread>
#include <vector>

#include "bind_common.h"
#include "core/execution.hpp"
#include "core/machine.hpp"
#include "core/sequence.hpp"

// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_choose_threads(int requested, double shared_bytes,
                               double bytes_per_thread) {
    const openprimer::Machine machine = openprimer::detect_machine();
    const openprimer::ThreadChoice choice = openprimer::choose_threads(
        static_cast<unsigned>(requested > 0 ? requested : 0),
        {openprimer::r::count_argument(shared_bytes, "shared_bytes"),
         openprimer::r::count_argument(bytes_per_thread, "bytes_per_thread")},
        machine);
    return Rcpp::List::create(
        Rcpp::Named("threads") = static_cast<int>(choice.threads),
        Rcpp::Named("limited_by_memory") = choice.limited_by_memory,
        Rcpp::Named("physical_cores") =
            static_cast<int>(machine.physical_cores),
        Rcpp::Named("available_memory") =
            static_cast<double>(machine.available_memory));
}

// [[Rcpp::export(rng = false)]]
Rcpp::CharacterVector
rcpp_reverse_complement(const Rcpp::CharacterVector &sequences) {
    const std::vector<std::string> input =
        openprimer::r::strings(sequences, "sequence");
    Rcpp::CharacterVector result(sequences.size());
    for (R_xlen_t i = 0; i < sequences.size(); ++i) {
        result[i] = openprimer::reverse_complement(
            input[static_cast<std::size_t>(i)],
            openprimer::r::label(sequences, i, "sequence"));
    }
    result.attr("names") = sequences.attr("names");
    return result;
}

// Sleeps for each item on the thread pool, so that tests can interrupt a
// running computation and let it time out.
// [[Rcpp::export(rng = false)]]
int rcpp_wait(int items, int milliseconds, int threads, double timeout) {
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    pool.parallel_for(
        static_cast<std::size_t>(items > 0 ? items : 0), 1,
        [&](const openprimer::Chunk &) {
            std::this_thread::sleep_for(
                std::chrono::milliseconds(milliseconds));
        },
        openprimer::r::control(timeout));
    return items;
}
