#include "core/lazy_coverage.hpp"

#include <bit>
#include <stdexcept>
#include <utility>
#include <vector>

#include "core/matching.hpp"
#include "core/scan.hpp"

namespace openprimer {

namespace {

// the sites by the matching rules, the 3' end rule of the gate and the extra
// filter: all that costs no free energy
CoverageMatrix ungated_rows(std::span<const Primer> primers,
                            const TemplateSet &templates,
                            const SiteFilter &filter, const SearchRules &rules,
                            const GateRules &gate, ThreadPool &pool,
                            std::size_t max_bytes, const Control &control) {
    // once for each primer: the filter is asked for every match
    std::vector<std::uint64_t> required;
    required.reserve(primers.size());
    for (const Primer &primer : primers) {
        required.push_back(
            required_positions(gate.required_3prime, primer.length()));
    }
    const SiteFilter cheap = [&](unsigned worker, const Match &match) {
        return (match.mismatches & required[match.primer]) == 0 &&
               (!filter || filter(worker, match));
    };
    return find_coverage(primers, templates, rules, pool, max_bytes, cheap,
                         control);
}

} // namespace

LazyCoverage::LazyCoverage(std::span<const Primer> primers,
                           const TemplateSet &templates, SiteFilter filter,
                           const SearchRules &rules, const GateRules &gate,
                           const ThermoConditions &conditions,
                           std::shared_ptr<EnergyCache> energies,
                           ThreadPool &pool, std::size_t max_bytes,
                           const Control &control)
    : primers_(primers), templates_(templates), filter_(std::move(filter)),
      rules_(rules), gate_(gate), conditions_(conditions),
      energies_(std::move(energies)),
      rows_(ungated_rows(primers, templates, filter_, rules, gate, pool,
                         max_bytes, control)),
      decided_(primers.size(), templates.size(), max_bytes) {}

void LazyCoverage::decide(std::span<const std::size_t> candidates,
                          std::span<const std::uint64_t> wanted,
                          ThreadPool &pool, const Control &control) {
    const std::size_t words = rows_.words_per_row();
    if (!wanted.empty() && wanted.size() != words) {
        throw std::invalid_argument("the templates asked for do not fit");
    }
    std::vector<PrimerTemplate> pairs;
    for (const std::size_t p : candidates) {
        if (p >= primers_.size()) {
            throw std::invalid_argument("an unknown candidate");
        }
        const auto row = rows_.row(p);
        const auto done = decided_.row(p);
        for (std::size_t w = 0; w < words; ++w) {
            std::uint64_t left = row[w] & ~done[w];
            if (!wanted.empty()) {
                left &= wanted[w];
            }
            for (; left != 0; left &= left - 1) {
                pairs.push_back({static_cast<std::uint32_t>(p),
                                 static_cast<std::uint32_t>(
                                     (w * 64) + static_cast<std::size_t>(
                                                    std::countr_zero(left)))});
            }
        }
    }
    if (pairs.empty()) {
        return;
    }
    if (!gate_object_ || gate_workers_ != pool.size()) {
        gate_object_ = std::make_unique<BindingGate>(
            primers_, templates_, conditions_, gate_, pool.size(), energies_);
        gate_workers_ = pool.size();
    }
    BindingGate &gate = *gate_object_;
    const SiteFilter combined = [&](unsigned worker, const Match &match) {
        return (!filter_ || filter_(worker, match)) &&
               gate.passes(worker, match);
    };
    // one byte per pair: the threads cannot share words of the rows
    std::vector<std::uint8_t> passes(pairs.size(), 0);
    scan_pairs(
        primers_, pairs, templates_, rules_, pool,
        [&](unsigned worker, std::size_t item, std::span<const Match> matches) {
            passes[item] = best_site(worker, matches, combined) != nullptr;
        },
        control);
    computed_ = gate.counts().computed;
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        const auto [p, t] = pairs[i];
        decided_.set(p, t);
        if (passes[i] == 0) {
            rows_.reset(p, t);
        }
    }
}

} // namespace openprimer
