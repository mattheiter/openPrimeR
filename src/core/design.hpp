#ifndef OPENPRIMER_CORE_DESIGN_HPP
#define OPENPRIMER_CORE_DESIGN_HPP

// One direction of a design on oriented templates: coverage of the candidates
// by the matching rules and the free energy gate, greedy selection, local
// search, and what a design can reach (roadmap section 4).
//
// The candidates are those that passed the hard limits; their penalty enters as
// a cost. Forward and reverse primers use the same code, the reverse ones on
// the reverse complements of the templates.

#include <cstddef>
#include <cstdint>
#include <span>
#include <unordered_map>
#include <vector>

#include "core/binding_quality.hpp"
#include "core/coverage.hpp"
#include "core/execution.hpp"
#include "core/feasibility.hpp"
#include "core/gate.hpp"
#include "core/greedy.hpp"
#include "core/lazy_coverage.hpp"
#include "core/local_search.hpp"
#include "core/search.hpp"
#include "core/thermo.hpp"

namespace openprimer {

struct DesignOptions {
    SearchRules rules;
    GateRules gate;
    ThermoConditions conditions;
    QualityRules quality;
    double beta = 0;             // weight of the binding quality
    double required = 1.0;       // share of the templates to cover
    std::size_t max_primers = 0; // 0 for no limit
    LocalSearchOptions local;    // iterations 0 skips the search
    SubsetOptions subsets;
    std::size_t max_bytes = std::size_t{1} << 31;
    // What the binding qualities that were asked for may take; beyond it the
    // rows of earlier candidates are dropped and computed again if needed. The
    // results do not depend on it.
    std::size_t max_quality_bytes = std::size_t{1} << 29;
    // The templates that count (one bit each, as a row of the coverage); empty
    // for all. The others are treated as covered, and `required` is the share
    // of those that count.
    std::vector<std::uint64_t> universe;
    // With several targets, the local search runs for the best one only, and
    // the others come without a lower bound and subsets: finding those costs
    // more than the selection itself.
    bool search_best_only = false;
};

struct DesignResult {
    std::vector<std::size_t> set;   // candidates, in the order of picking
    std::vector<std::size_t> curve; // covered templates after each greedy
                                    // pick
    std::size_t greedy_size = 0;    // before the local search
    LocalSearchResult local;
    std::vector<bool> covered; // per template, by the final set
    std::size_t coverable = 0;
    GreedyStop stop = GreedyStop::complete;
    IndependentBound bound;            // lower bound for the covered templates
    std::vector<SubsetResult> subsets; // best subsets of the final set
    std::size_t gate_computed = 0;     // energies computed by the gate so far
    double cost = 0;                   // the summed cost of the set
};

// One run of the selection on the same coverage: the candidates it may use
// (empty for all).
struct DesignTarget {
    std::vector<std::uint8_t> allowed;
};

// What could take the place of one primer of a set without losing coverage.
struct Replacements {
    // whether it covers a template that no other primer of the set covers; if
    // not, it can be dropped and there are no candidates
    bool needed = false;
    // candidates outside the set that cover all those templates: the cheapest
    // first, among them those that cover most
    std::vector<std::size_t> candidates;
};

// The coverage of the candidates of one direction and the binding qualities
// asked for so far. The free energy gate is applied to a pair of candidate and
// template when something depends on it (core/lazy_coverage.hpp); the results
// are those of a gate applied to every pair, except that the lower bound may be
// weaker. Found once, it serves any number of selections: the melting
// temperature windows, the final design and the repairs. The results are those
// of a coverage found anew for each of them.
class DesignCoverage {
public:
    // Finds the coverage, using the rules, gate, conditions, quality rules and
    // max_bytes of the options. `primers` and `templates`, and what `filter`
    // refers to, must outlive the object.
    DesignCoverage(std::span<const Primer> primers,
                   const TemplateSet &templates, SiteFilter filter,
                   const DesignOptions &options, ThreadPool &pool,
                   const Control &control = {});

    // One result per target, in order. Of the options, those that are not
    // named at the constructor are used; those that are, are the constructor's.
    std::vector<DesignResult> select(std::span<const double> cost,
                                     const DesignOptions &options,
                                     std::span<const DesignTarget> targets,
                                     ThreadPool &pool,
                                     const Control &control = {});

    // Gates every pair now, as a reference for the tests and measurements: what
    // is selected afterwards does not change, only the lower bound may be
    // stronger.
    void decide_all(ThreadPool &pool, const Control &control = {});

    // For the repair of a set: replacements for set[position] among the
    // candidates in `allowed` (empty for all), at most `limit` of them.
    Replacements replacements(std::span<const std::size_t> set,
                              std::size_t position,
                              std::span<const double> cost,
                              std::span<const std::uint8_t> allowed,
                              std::size_t limit, ThreadPool &pool,
                              const Control &control = {});

    // For each of the candidates, its summed binding quality on the templates
    // that set[position] alone covers.
    std::vector<double>
    replacement_quality(std::span<const std::size_t> set, std::size_t position,
                        std::span<const std::size_t> candidates,
                        ThreadPool &pool, const Control &control = {});

    // What a set that was changed afterwards covers and costs, its lower bound
    // and its best subsets; the other fields of the result are left empty.
    DesignResult assess(std::span<const std::size_t> set,
                        std::span<const double> cost,
                        const SubsetOptions &subsets,
                        std::span<const std::uint8_t> allowed, ThreadPool &pool,
                        const Control &control = {});

    [[nodiscard]] std::size_t candidates() const noexcept {
        return primers_.size();
    }
    // Computes the binding qualities of a candidate on the templates in
    // `wanted`, which it covers, before they are asked for one by one: a gain
    // needs them only for the templates that are not covered yet.
    void prepare_qualities(std::size_t primer,
                           std::span<const std::uint32_t> wanted,
                           ThreadPool &pool, const Control &control = {});
    // how many candidates have their binding qualities computed
    [[nodiscard]] std::size_t quality_rows() const noexcept {
        return rows_.size();
    }
    // the memory of these rows
    [[nodiscard]] std::size_t quality_bytes() const noexcept {
        return row_bytes_;
    }

private:
    // The qualities of one candidate: one value for each template it covers,
    // and for each word of its coverage row the number of values before it. A
    // value for every template would take gigabytes for large template sets.
    struct QualityRow {
        // the coverage row when the qualities were first asked for; the row can
        // only lose templates later
        std::vector<std::uint64_t> bits;
        std::vector<std::uint32_t> before;
        std::vector<float> values;
        // 1 for the values that are computed; they are computed on demand
        std::vector<std::uint8_t> done;
    };

    // the templates that set[position] covers and no other primer of the set;
    // the primers of the set must be decided
    [[nodiscard]] std::vector<std::uint64_t>
    covered_alone(std::span<const std::size_t> set, std::size_t position) const;
    void check_set(std::span<const std::size_t> set) const;
    void measure(DesignResult &result, std::span<const double> cost) const;
    void summarize(DesignResult &result, std::span<const double> cost,
                   const SubsetOptions &subsets,
                   std::span<const std::uint8_t> allowed, ThreadPool &pool,
                   const Control &control) const;
    [[nodiscard]] const CoverageMatrix &coverage() const noexcept {
        return coverage_.rows();
    }
    double quality(std::size_t primer, std::size_t tmpl, ThreadPool &pool,
                   const Control &control);
    QualityRow make_row(std::size_t primer) const;
    // computes the values of the templates in `wanted` (all that the candidate
    // covers if empty) that are not there yet
    void fill_qualities(std::size_t primer, QualityRow &row,
                        std::span<const std::uint32_t> wanted, ThreadPool &pool,
                        const Control &control);
    // the row of a candidate, made when first asked for
    QualityRow &row_of(std::size_t primer);
    // drops all rows if they take more than the budget; only where no row is
    // in use
    void trim_rows();

    std::span<const Primer> primers_;
    const TemplateSet &templates_;
    SiteFilter filter_;
    SearchRules rules_;
    GateRules gate_;
    ThermoConditions conditions_;
    QualityRules quality_;
    // thal's energies of the sites, found by the gate and used by the qualities
    std::shared_ptr<EnergyCache> energies_;
    LazyCoverage coverage_;
    std::unordered_map<std::size_t, QualityRow> rows_;
    std::size_t row_bytes_ = 0;
    std::size_t row_budget_ = 0;
    // the row asked for last; rows stay where they are when others are added
    std::size_t last_ = static_cast<std::size_t>(-1);
    QualityRow *last_row_ = nullptr;
};

// `cost` has one value per candidate (lambda times its penalty, plus any other
// cost); `filter` is an extra criterion of a site, for example the effect on
// amino acids, or empty.
DesignResult design_direction(std::span<const Primer> primers,
                              const TemplateSet &templates,
                              std::span<const double> cost,
                              const SiteFilter &filter,
                              const DesignOptions &options, ThreadPool &pool,
                              const Control &control = {});

// The coverage is found once; the selection runs for each target, for example
// for each melting temperature window. One result per target, in order.
std::vector<DesignResult>
design_targets(std::span<const Primer> primers, const TemplateSet &templates,
               std::span<const double> cost, const SiteFilter &filter,
               const DesignOptions &options,
               std::span<const DesignTarget> targets, ThreadPool &pool,
               const Control &control = {});

} // namespace openprimer

#endif
