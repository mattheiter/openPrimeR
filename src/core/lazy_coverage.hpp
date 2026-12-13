#ifndef OPENPRIMER_CORE_LAZY_COVERAGE_HPP
#define OPENPRIMER_CORE_LAZY_COVERAGE_HPP

// The coverage of a design, with the free energy gate applied only to the
// pairs of candidate and template that are asked for (ticket P01-05).
//
// The rows start with the pairs that have a site by the matching rules, the 3'
// end rule and the extra filter. A pair stays in its row until the gate was
// asked about it and no such site of it passes. So a row is never below the
// gated one, and it equals it on the pairs that are decided: a selection that
// decides what it reads picks what it would pick on the gated coverage, and a
// bound of what can be done with the rows holds for the gated ones too.

#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>

#include "core/coverage.hpp"
#include "core/execution.hpp"
#include "core/gate.hpp"
#include "core/search.hpp"
#include "core/thermo.hpp"

namespace openprimer {

class LazyCoverage {
public:
    // Searches the sites. `primers` and `templates`, and what `filter` refers
    // to, must outlive the object. Throws ResultTooLarge if the rows would need
    // more than max_bytes.
    LazyCoverage(std::span<const Primer> primers, const TemplateSet &templates,
                 SiteFilter filter, const SearchRules &rules,
                 const GateRules &gate, const ThermoConditions &conditions,
                 std::shared_ptr<EnergyCache> energies, ThreadPool &pool,
                 std::size_t max_bytes, const Control &control = {});

    // the rows; decide() removes pairs from them
    [[nodiscard]] const CoverageMatrix &rows() const noexcept { return rows_; }

    // Gates the pairs of these candidates on the templates of `wanted` (one bit
    // each, as a row; empty for all) that are not decided yet. If it throws,
    // nothing changes. Not while the rows are read by another thread.
    void decide(std::span<const std::size_t> candidates,
                std::span<const std::uint64_t> wanted, ThreadPool &pool,
                const Control &control = {});

    // energies computed by thal so far
    [[nodiscard]] std::size_t computed() const noexcept { return computed_; }

private:
    std::span<const Primer> primers_;
    const TemplateSet &templates_;
    SiteFilter filter_;
    SearchRules rules_;
    GateRules gate_;
    ThermoConditions conditions_;
    std::shared_ptr<EnergyCache> energies_;
    CoverageMatrix rows_;
    // the pairs that are decided
    CoverageMatrix decided_;
    // One gate for all calls, so that the simple energies that its workers
    // keep are reused: a design asks about a few hundred pairs at a time,
    // thousands of times (ticket P01-04).
    std::unique_ptr<BindingGate> gate_object_;
    unsigned gate_workers_ = 0;
    std::size_t computed_ = 0;
};

} // namespace openprimer

#endif
