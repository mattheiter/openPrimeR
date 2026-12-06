#include "core/design.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <memory>
#include <unordered_map>

namespace openprimer {

namespace {

// binding qualities of a candidate on every template it covers, computed when
// first asked for
class Qualities {
public:
    Qualities(std::span<const Primer> primers, const TemplateSet &templates,
              const DesignOptions &options, const SiteFilter &extra,
              ThreadPool &pool, const Control &control)
        : primers_(primers), templates_(templates), options_(options),
          extra_(extra), pool_(pool), control_(control) {}

    double operator()(std::size_t primer, std::size_t tmpl) {
        auto found = rows_.find(primer);
        if (found == rows_.end()) {
            found = rows_.emplace(primer, compute(primer)).first;
        }
        return found->second[tmpl];
    }

private:
    std::vector<float> compute(std::size_t primer) {
        const Primer &one = primers_[primer];
        BindingGate gate(std::span<const Primer>(&one, 1), templates_,
                         options_.conditions, options_.gate, pool_.size());
        const SiteFilter filter = [&](unsigned worker, const Match &match) {
            return gate.passes(worker, match) &&
                   (!extra_ || extra_(worker, match));
        };
        const std::vector<Match> sites = find_sites(
            std::span<const Primer>(&one, 1), templates_, options_.rules, pool_,
            Sites::best, std::size_t{1} << 26, filter, control_);
        std::vector<float> row(templates_.size(), 0.0F);
        // the sites are few; energies are computed one after another by the
        // calling thread, which is worker 0 of a gate made for the pool
        for (const Match &match : sites) {
            const double energy =
                gate.energy(0, match, options_.quality.saturation);
            row[match.template_index] = static_cast<float>(binding_quality(
                energy, static_cast<unsigned>(std::popcount(match.mismatches)),
                options_.quality));
        }
        return row;
    }

    std::span<const Primer> primers_;
    const TemplateSet &templates_;
    const DesignOptions &options_;
    const SiteFilter &extra_;
    ThreadPool &pool_;
    const Control &control_;
    std::unordered_map<std::size_t, std::vector<float>> rows_;
};

} // namespace

DesignResult design_direction(std::span<const Primer> primers,
                              const TemplateSet &templates,
                              std::span<const double> cost,
                              const SiteFilter &filter,
                              const DesignOptions &options, ThreadPool &pool,
                              const Control &control) {
    if (cost.size() != primers.size()) {
        throw std::invalid_argument("every candidate needs a cost");
    }
    options.quality.check();
    DesignResult result;
    BindingGate gate(primers, templates, options.conditions, options.gate,
                     pool.size());
    const SiteFilter combined = [&](unsigned worker, const Match &match) {
        return (!filter || filter(worker, match)) && gate.passes(worker, match);
    };
    const CoverageMatrix coverage =
        find_coverage(primers, templates, options.rules, pool,
                      options.max_bytes, combined, control);
    result.gate_computed = gate.counts().computed;

    std::vector<double> factor(primers.size());
    for (std::size_t p = 0; p < factor.size(); ++p) {
        factor[p] = std::exp(-cost[p]);
    }
    Qualities qualities(primers, templates, options, filter, pool, control);
    const QualityFn quality = [&](std::size_t p, std::size_t t) {
        return qualities(p, t);
    };
    GreedyOptions greedy;
    greedy.beta = options.beta;
    greedy.required = options.required;
    greedy.max_primers = options.max_primers;
    const GreedyResult picked =
        greedy_select(coverage, factor, {}, quality, greedy, pool, control);
    result.stop = picked.stop;
    result.coverable = picked.coverable;
    for (const GreedyPick &pick : picked.picks) {
        result.set.push_back(pick.primer);
        result.curve.push_back(pick.covered);
    }
    result.greedy_size = result.set.size();

    if (options.local.max_iterations > 0 && result.set.size() > 1 &&
        picked.stop != GreedyStop::interrupted && options.required >= 1.0 &&
        options.max_primers == 0) {
        LocalSearchOptions local = options.local;
        local.beta = options.beta;
        result.local = local_search(coverage, cost, {}, quality, result.set,
                                    local, pool, control);
        result.set = result.local.set;
    }

    std::vector<std::uint64_t> bits(coverage.words_per_row(), 0);
    for (const std::size_t p : result.set) {
        const auto row = coverage.row(p);
        for (std::size_t w = 0; w < bits.size(); ++w) {
            bits[w] |= row[w];
        }
    }
    result.covered.assign(templates.size(), false);
    for (std::size_t t = 0; t < templates.size(); ++t) {
        result.covered[t] = ((bits[t / 64] >> (t % 64)) & 1U) != 0;
    }
    result.bound = independent_bound(coverage, {}, bits, pool, control);
    std::vector<double> merit(result.set.size());
    for (std::size_t k = 0; k < merit.size(); ++k) {
        merit[k] = -cost[result.set[k]];
    }
    result.subsets =
        best_subsets(coverage, result.set, merit, options.subsets, control);
    return result;
}

} // namespace openprimer
