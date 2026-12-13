// Binding of the design engine: selection of primers from a coverage.

#include <Rcpp.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "bind_common.h"
#include "core/coverage.hpp"
#include "core/design.hpp"
#include "core/execution.hpp"
#include "core/greedy.hpp"
#include "core/thermo.hpp"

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
        // the quality of an event is looked up by bisection
        if (!std::is_sorted(indices[p].begin(), indices[p].end())) {
            Rcpp::stop("The templates of candidate %d must be sorted.",
                       static_cast<int>(p) + 1);
        }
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
        max_primers > 0
            ? openprimer::r::count_argument(max_primers, "max_primers")
            : 0;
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

static Rcpp::List design_result_list(const openprimer::DesignResult &result) {
    Rcpp::IntegerVector chosen(static_cast<R_xlen_t>(result.set.size()));
    for (std::size_t i = 0; i < result.set.size(); ++i) {
        chosen[static_cast<R_xlen_t>(i)] = static_cast<int>(result.set[i]) + 1;
    }
    Rcpp::IntegerVector curve(static_cast<R_xlen_t>(result.curve.size()));
    for (std::size_t i = 0; i < result.curve.size(); ++i) {
        curve[static_cast<R_xlen_t>(i)] = static_cast<int>(result.curve[i]);
    }
    Rcpp::IntegerVector subset_size(
        static_cast<R_xlen_t>(result.subsets.size()));
    Rcpp::IntegerVector subset_covered(subset_size.size());
    Rcpp::LogicalVector subset_exact(subset_size.size());
    Rcpp::List subset_members(subset_size.size());
    for (std::size_t i = 0; i < result.subsets.size(); ++i) {
        const auto &one = result.subsets[i];
        const auto k = static_cast<R_xlen_t>(i);
        subset_size[k] = static_cast<int>(one.size);
        subset_covered[k] = static_cast<int>(one.covered);
        subset_exact[k] = one.exact;
        Rcpp::IntegerVector members(static_cast<R_xlen_t>(one.members.size()));
        for (std::size_t m = 0; m < one.members.size(); ++m) {
            members[static_cast<R_xlen_t>(m)] =
                static_cast<int>(one.members[m]) + 1;
        }
        subset_members[k] = members;
    }
    const char *reasons[] = {"complete", "target", "max_primers",
                             "interrupted"};
    return Rcpp::List::create(
        Rcpp::Named("set") = chosen, Rcpp::Named("curve") = curve,
        Rcpp::Named("greedy_size") = static_cast<int>(result.greedy_size),
        Rcpp::Named("stop") = reasons[static_cast<int>(result.stop)],
        Rcpp::Named("coverable") = static_cast<int>(result.coverable),
        Rcpp::Named("covered") =
            Rcpp::LogicalVector(result.covered.begin(), result.covered.end()),
        Rcpp::Named("lower_bound") = static_cast<int>(result.bound.size),
        Rcpp::Named("subset_size") = subset_size,
        Rcpp::Named("subset_covered") = subset_covered,
        Rcpp::Named("subset_exact") = subset_exact,
        Rcpp::Named("subset_members") = subset_members,
        Rcpp::Named("local_iterations") =
            static_cast<int>(result.local.iterations),
        Rcpp::Named("local_improvements") =
            static_cast<int>(result.local.improvements),
        Rcpp::Named("local_dropped") = static_cast<int>(result.local.dropped),
        Rcpp::Named("local_swaps") = static_cast<int>(result.local.swaps),
        Rcpp::Named("local_interrupted") = result.local.interrupted,
        Rcpp::Named("cost") = result.cost);
}

namespace {

// The coverage of one direction with everything it refers to. It lives on the
// heap and does not move.
struct DesignHandle {
    std::vector<openprimer::Primer> primers;
    openprimer::TemplateSet templates;
    std::vector<openprimer::Coding> coding;
    std::optional<openprimer::DesignCoverage> coverage;
};

DesignHandle &design_handle(SEXP pointer) {
    const Rcpp::XPtr<DesignHandle> handle(pointer);
    if (handle.get() == nullptr) {
        Rcpp::stop("the coverage of the design is no longer valid");
    }
    return *handle;
}

// candidates counted from 1 in R, from 0 in the core
std::vector<std::size_t> indices(const Rcpp::IntegerVector &values) {
    std::vector<std::size_t> out;
    out.reserve(static_cast<std::size_t>(values.size()));
    for (const int v : values) {
        if (v == NA_INTEGER || v < 1) {
            Rcpp::stop("candidates are counted from 1");
        }
        out.push_back(static_cast<std::size_t>(v) - 1);
    }
    return out;
}

std::vector<std::uint8_t> marks(const Rcpp::LogicalVector &values) {
    std::vector<std::uint8_t> out;
    out.reserve(static_cast<std::size_t>(values.size()));
    for (const int v : values) {
        out.push_back(v == TRUE ? 1 : 0);
    }
    return out;
}

} // namespace

// The coverage of the candidates of one direction (core/design.hpp), kept for
// any number of selections. Templates are given as for rcpp_binding_sites, with
// the allowed regions.
// [[Rcpp::export(rng = false)]]
SEXP rcpp_design_coverage(const Rcpp::CharacterVector &primers,
                          const Rcpp::CharacterVector &templates,
                          const Rcpp::IntegerVector &region_begin,
                          const Rcpp::IntegerVector &region_end, bool reverse,
                          const std::string &region_definition,
                          int max_mismatches, double required_3prime,
                          double max_free_energy, int max_loop,
                          const Rcpp::NumericVector &concentrations,
                          double saturation, double mismatch_factor,
                          double gate_temperature, double per_variant,
                          const Rcpp::IntegerVector &coding_state,
                          const Rcpp::IntegerVector &coding_begin,
                          const Rcpp::IntegerVector &coding_phase, int threads,
                          double timeout) {
    if (max_mismatches < 0) {
        Rcpp::stop("the number of mismatches must not be negative");
    }
    if (max_loop < 2 || max_loop > 30) {
        Rcpp::stop("the longest loop must be 2 to 30 bases");
    }
    if (region_definition != "within" && region_definition != "any") {
        Rcpp::stop("the region definition must be 'within' or 'any'");
    }
    std::vector<openprimer::Primer> encoded = openprimer::r::primers(primers);
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    openprimer::TemplateSet set(
        openprimer::r::templates(templates, region_begin, region_end, pool,
                                 reverse),
        &pool, openprimer::r::control(R_PosInf));
    const openprimer::RegionRule definition =
        region_definition == "within" ? openprimer::RegionRule::within
                                      : openprimer::RegionRule::overlap;
    std::vector<openprimer::Coding> coding = openprimer::r::codings(
        coding_state, coding_begin, coding_phase, templates.size());
    auto handle = std::make_unique<DesignHandle>(DesignHandle{
        std::move(encoded), std::move(set), std::move(coding), std::nullopt});

    openprimer::DesignOptions options;
    options.rules.max_mismatches = static_cast<std::size_t>(max_mismatches);
    options.rules.required_3prime =
        openprimer::r::count_argument(required_3prime, "required_3prime");
    options.rules.region = definition;
    options.gate.max_free_energy = max_free_energy;
    options.gate.per_variant = per_variant;
    options.gate.required_3prime = options.rules.required_3prime;
    options.conditions = openprimer::thermo_conditions(
        openprimer::r::pcr_conditions(concentrations), gate_temperature);
    options.conditions.max_loop = max_loop;
    options.quality.cutoff = max_free_energy;
    options.quality.saturation = saturation;
    options.quality.mismatch_factor = mismatch_factor;
    try {
        handle->coverage.emplace(
            handle->primers, handle->templates,
            openprimer::r::coding_filter(handle->primers, handle->templates,
                                         handle->coding, definition, reverse),
            options, pool, openprimer::r::control(timeout));
    } catch (const std::invalid_argument &problem) {
        Rcpp::stop("%s", problem.what());
    }
    return Rcpp::XPtr<DesignHandle>(handle.release(), true);
}

// Frees the coverage of a design; the handle is not usable afterwards.
// [[Rcpp::export(rng = false)]]
void rcpp_design_release(SEXP pointer) {
    Rcpp::XPtr<DesignHandle> handle(pointer);
    handle.release();
}

// One selection for each of several targets on one coverage: `targets` is a
// list of logical vectors, the candidates each may use (an empty list for one
// target that may use all); `universe` marks the templates that count (empty
// for all); `cost` is lambda times the penalty of each candidate. Returns for
// each the set (candidates counted from 1), the greedy curve, the final
// coverage, the lower bound, the best subsets and the numbers of the search.
// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_design_select(SEXP pointer, const Rcpp::NumericVector &cost,
                              double beta, double required, double max_primers,
                              int local_iterations, double seed,
                              int exact_limit, const Rcpp::List &targets,
                              const Rcpp::LogicalVector &universe,
                              bool search_best_only, int threads,
                              double timeout) {
    DesignHandle &handle = design_handle(pointer);
    if (static_cast<std::size_t>(cost.size()) != handle.primers.size()) {
        Rcpp::stop("every candidate needs a cost");
    }
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    const openprimer::TemplateSet &set = handle.templates;
    openprimer::DesignOptions options;
    options.beta = beta;
    options.required = required;
    options.max_primers =
        max_primers > 0
            ? openprimer::r::count_argument(max_primers, "max_primers")
            : 0;
    options.local.max_iterations =
        local_iterations > 0 ? static_cast<std::size_t>(local_iterations) : 0;
    options.local.seed = openprimer::r::count_argument(seed, "seed");
    options.subsets.exact_limit =
        exact_limit > 0 ? static_cast<std::size_t>(exact_limit) : 0;
    const std::vector<double> costs(cost.begin(), cost.end());
    if (universe.size() != 0) {
        if (static_cast<std::size_t>(universe.size()) != set.size()) {
            Rcpp::stop("the universe needs one entry for each template");
        }
        options.universe.assign((set.size() + 63) / 64, 0);
        for (R_xlen_t t = 0; t < universe.size(); ++t) {
            if (universe[t] == TRUE) {
                options.universe[static_cast<std::size_t>(t) / 64] |=
                    std::uint64_t{1} << (static_cast<std::size_t>(t) % 64);
            }
        }
    }
    options.search_best_only = search_best_only;
    std::vector<openprimer::DesignTarget> runs(
        targets.size() == 0 ? 1 : static_cast<std::size_t>(targets.size()));
    for (R_xlen_t k = 0; k < targets.size(); ++k) {
        const Rcpp::LogicalVector mask = targets[k];
        if (static_cast<std::size_t>(mask.size()) != handle.primers.size()) {
            Rcpp::stop("every target needs a decision for each candidate");
        }
        auto &allowed = runs[static_cast<std::size_t>(k)].allowed;
        allowed.resize(handle.primers.size());
        for (R_xlen_t p = 0; p < mask.size(); ++p) {
            allowed[static_cast<std::size_t>(p)] = mask[p] == TRUE ? 1 : 0;
        }
    }
    std::vector<openprimer::DesignResult> results;
    try {
        results = handle.coverage->select(costs, options, runs, pool,
                                          openprimer::r::control(timeout));
    } catch (const std::invalid_argument &problem) {
        Rcpp::stop("%s", problem.what());
    }
    Rcpp::List out(static_cast<R_xlen_t>(results.size()));
    for (std::size_t r = 0; r < results.size(); ++r) {
        out[static_cast<R_xlen_t>(r)] = design_result_list(results[r]);
    }
    return out;
}

// What could take the place of the primer at `position` (counted from 1) of a
// set of candidates (counted from 1), among those `allowed` marks: whether it
// covers templates no other covers, and the candidates that cover all of
// those, cheapest first, at most `limit` (core/design.hpp).
// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_design_replacements(SEXP pointer,
                                    const Rcpp::IntegerVector &set,
                                    int position,
                                    const Rcpp::NumericVector &cost,
                                    const Rcpp::LogicalVector &allowed,
                                    int limit, int threads, double timeout) {
    DesignHandle &handle = design_handle(pointer);
    const std::vector<std::size_t> members = indices(set);
    const std::vector<double> costs(cost.begin(), cost.end());
    const std::vector<std::uint8_t> mask = marks(allowed);
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    openprimer::Replacements found;
    try {
        found = handle.coverage->replacements(
            members, static_cast<std::size_t>(position) - 1, costs, mask,
            limit > 0 ? static_cast<std::size_t>(limit) : 0, pool,
            openprimer::r::control(timeout));
    } catch (const std::invalid_argument &problem) {
        Rcpp::stop("%s", problem.what());
    }
    Rcpp::IntegerVector candidates(
        static_cast<R_xlen_t>(found.candidates.size()));
    for (std::size_t i = 0; i < found.candidates.size(); ++i) {
        candidates[static_cast<R_xlen_t>(i)] =
            static_cast<int>(found.candidates[i]) + 1;
    }
    return Rcpp::List::create(Rcpp::Named("needed") = found.needed,
                              Rcpp::Named("candidates") = candidates);
}

// The summed binding quality of each of `candidates` on the templates that only
// the primer at `position` of the set covers.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector rcpp_design_replacement_quality(
    SEXP pointer, const Rcpp::IntegerVector &set, int position,
    const Rcpp::IntegerVector &candidates, int threads, double timeout) {
    DesignHandle &handle = design_handle(pointer);
    const std::vector<std::size_t> members = indices(set);
    const std::vector<std::size_t> wanted = indices(candidates);
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    std::vector<double> sums;
    try {
        sums = handle.coverage->replacement_quality(
            members, static_cast<std::size_t>(position) - 1, wanted, pool,
            openprimer::r::control(timeout));
    } catch (const std::invalid_argument &problem) {
        Rcpp::stop("%s", problem.what());
    }
    return Rcpp::NumericVector(sums.begin(), sums.end());
}

// A set that was changed after its selection, with its coverage, cost, lower
// bound and best subsets, in the form of a result of rcpp_design_select.
// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_design_assess(SEXP pointer, const Rcpp::IntegerVector &set,
                              const Rcpp::NumericVector &cost,
                              const Rcpp::LogicalVector &allowed,
                              int exact_limit, int threads, double timeout) {
    DesignHandle &handle = design_handle(pointer);
    const std::vector<std::size_t> members = indices(set);
    const std::vector<double> costs(cost.begin(), cost.end());
    const std::vector<std::uint8_t> mask = marks(allowed);
    openprimer::SubsetOptions subsets;
    subsets.exact_limit =
        exact_limit > 0 ? static_cast<std::size_t>(exact_limit) : 0;
    openprimer::ThreadPool pool(
        static_cast<unsigned>(threads > 0 ? threads : 1));
    openprimer::DesignResult result;
    try {
        result = handle.coverage->assess(members, costs, subsets, mask, pool,
                                         openprimer::r::control(timeout));
    } catch (const std::invalid_argument &problem) {
        Rcpp::stop("%s", problem.what());
    }
    return design_result_list(result);
}

// The best subsets of every size of a set of primers (core/feasibility.hpp).
// `covered` lists, for each primer, the templates it covers, counted from 1;
// `merit` breaks ties (larger is better). Exact up to `exact_limit` primers.
// Stops with an error after `timeout` seconds or on an interrupt.
// [[Rcpp::export(rng = false)]]
Rcpp::List rcpp_best_subsets(const Rcpp::List &covered, int templates,
                             const Rcpp::NumericVector &merit, int exact_limit,
                             double timeout) {
    const auto primers = static_cast<std::size_t>(covered.size());
    if (templates < 0 || exact_limit < 0) {
        Rcpp::stop("the number of templates and the limit must not be "
                   "negative");
    }
    if (static_cast<std::size_t>(merit.size()) != primers) {
        Rcpp::stop("every primer needs a merit");
    }
    openprimer::CoverageMatrix coverage(
        primers, static_cast<std::size_t>(templates), std::size_t{1} << 31);
    for (std::size_t p = 0; p < primers; ++p) {
        const Rcpp::IntegerVector row = covered[static_cast<R_xlen_t>(p)];
        for (const int t : row) {
            if (t == NA_INTEGER || t < 1 || t > templates) {
                Rcpp::stop("primer %d covers a template that does not exist",
                           static_cast<int>(p) + 1);
            }
            coverage.set(p, static_cast<std::size_t>(t) - 1);
        }
    }
    std::vector<std::size_t> set(primers);
    for (std::size_t p = 0; p < primers; ++p) {
        set[p] = p;
    }
    const std::vector<double> values(merit.begin(), merit.end());
    openprimer::SubsetOptions options;
    options.exact_limit = static_cast<std::size_t>(exact_limit);
    std::vector<openprimer::SubsetResult> found;
    try {
        found = openprimer::best_subsets(coverage, set, values, options,
                                         openprimer::r::control(timeout));
    } catch (const std::invalid_argument &problem) {
        Rcpp::stop("%s", problem.what());
    }
    Rcpp::IntegerVector size(static_cast<R_xlen_t>(found.size()));
    Rcpp::IntegerVector count(size.size());
    Rcpp::LogicalVector exact(size.size());
    Rcpp::List members(size.size());
    for (std::size_t i = 0; i < found.size(); ++i) {
        const auto k = static_cast<R_xlen_t>(i);
        size[k] = static_cast<int>(found[i].size);
        count[k] = static_cast<int>(found[i].covered);
        exact[k] = found[i].exact;
        Rcpp::IntegerVector ids(static_cast<R_xlen_t>(found[i].members.size()));
        for (std::size_t m = 0; m < found[i].members.size(); ++m) {
            ids[static_cast<R_xlen_t>(m)] =
                static_cast<int>(found[i].members[m]) + 1;
        }
        members[k] = ids;
    }
    return Rcpp::List::create(
        Rcpp::Named("size") = size, Rcpp::Named("covered") = count,
        Rcpp::Named("exact") = exact, Rcpp::Named("members") = members);
}
