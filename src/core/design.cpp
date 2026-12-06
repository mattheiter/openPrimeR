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

std::vector<DesignResult>
design_targets(std::span<const Primer> primers, const TemplateSet &templates,
               std::span<const double> cost, const SiteFilter &filter,
               const DesignOptions &options,
               std::span<const DesignTarget> targets, ThreadPool &pool,
               const Control &control) {
    if (cost.size() != primers.size()) {
        throw std::invalid_argument("every candidate needs a cost");
    }
    options.quality.check();
    BindingGate gate(primers, templates, options.conditions, options.gate,
                     pool.size());
    const SiteFilter combined = [&](unsigned worker, const Match &match) {
        return (!filter || filter(worker, match)) && gate.passes(worker, match);
    };
    const CoverageMatrix coverage =
        find_coverage(primers, templates, options.rules, pool,
                      options.max_bytes, combined, control);
    const std::size_t computed = gate.counts().computed;

    std::vector<double> factor(primers.size());
    for (std::size_t p = 0; p < factor.size(); ++p) {
        factor[p] = std::exp(-cost[p]);
    }
    Qualities qualities(primers, templates, options, filter, pool, control);
    const QualityFn quality = [&](std::size_t p, std::size_t t) {
        return qualities(p, t);
    };
    const std::size_t words = coverage.words_per_row();
    // templates that do not count are covered from the start
    std::vector<std::uint64_t> outside(words, 0);
    double required = options.required;
    if (!options.universe.empty()) {
        if (options.universe.size() != words) {
            throw std::invalid_argument("the universe does not fit");
        }
        std::size_t counted = 0;
        for (std::size_t t = 0; t < templates.size(); ++t) {
            if (((options.universe[t / 64] >> (t % 64)) & 1U) != 0) {
                ++counted;
            } else {
                outside[t / 64] |= std::uint64_t{1} << (t % 64);
            }
        }
        const auto total = static_cast<double>(templates.size());
        const auto inside = static_cast<double>(counted);
        required =
            counted == 0
                ? 1.0
                : ((total - inside) + (options.required * inside)) / total;
    }

    // what a result says about its set
    auto summarize = [&](DesignResult &result,
                         std::span<const std::uint8_t> allowed) {
        std::vector<std::uint64_t> bits(words, 0);
        for (const std::size_t p : result.set) {
            const auto row = coverage.row(p);
            for (std::size_t w = 0; w < words; ++w) {
                bits[w] |= row[w];
            }
        }
        result.covered.assign(templates.size(), false);
        for (std::size_t t = 0; t < templates.size(); ++t) {
            result.covered[t] = ((bits[t / 64] >> (t % 64)) & 1U) != 0;
        }
        result.bound =
            independent_bound(coverage, allowed, bits, pool, control);
        std::vector<double> merit(result.set.size());
        result.cost = 0;
        for (std::size_t k = 0; k < merit.size(); ++k) {
            merit[k] = -cost[result.set[k]];
            result.cost += cost[result.set[k]];
        }
        result.subsets =
            best_subsets(coverage, result.set, merit, options.subsets, control);
    };
    const bool may_search =
        options.local.max_iterations > 0 && options.required >= 1.0 &&
        options.max_primers == 0 && options.universe.empty();
    auto search = [&](DesignResult &result,
                      std::span<const std::uint8_t> allowed) {
        LocalSearchOptions local = options.local;
        local.beta = options.beta;
        result.local = local_search(coverage, cost, allowed, quality,
                                    result.set, local, pool, control);
        result.set = result.local.set;
    };

    std::vector<DesignResult> results;
    results.reserve(targets.size());
    for (const DesignTarget &target : targets) {
        DesignResult result;
        result.gate_computed = computed;
        const std::span<const std::uint8_t> allowed(target.allowed);
        GreedyOptions greedy;
        greedy.beta = options.beta;
        greedy.required = required;
        greedy.max_primers = options.max_primers;
        greedy.already = outside;
        const GreedyResult picked = greedy_select(
            coverage, factor, allowed, quality, greedy, pool, control);
        result.stop = picked.stop;
        result.coverable = picked.coverable;
        for (const GreedyPick &pick : picked.picks) {
            result.set.push_back(pick.primer);
            result.curve.push_back(pick.covered);
        }
        result.greedy_size = result.set.size();
        if (may_search && !options.search_best_only && result.set.size() > 1 &&
            picked.stop != GreedyStop::interrupted) {
            search(result, allowed);
        }
        summarize(result, allowed);
        results.push_back(std::move(result));
    }
    if (may_search && options.search_best_only && !results.empty()) {
        // the local search runs for the best target only
        std::size_t best = 0;
        auto count = [](const DesignResult &r) {
            return static_cast<std::size_t>(
                std::count(r.covered.begin(), r.covered.end(), true));
        };
        for (std::size_t k = 1; k < results.size(); ++k) {
            const std::size_t a = count(results[k]);
            const std::size_t b = count(results[best]);
            if (a > b || (a == b &&
                          (results[k].set.size() < results[best].set.size() ||
                           (results[k].set.size() == results[best].set.size() &&
                            results[k].cost < results[best].cost)))) {
                best = k;
            }
        }
        DesignResult &chosen = results[best];
        if (chosen.set.size() > 1 && chosen.stop != GreedyStop::interrupted) {
            const std::span<const std::uint8_t> allowed(targets[best].allowed);
            search(chosen, allowed);
            summarize(chosen, allowed);
        }
    }
    return results;
}

DesignResult design_direction(std::span<const Primer> primers,
                              const TemplateSet &templates,
                              std::span<const double> cost,
                              const SiteFilter &filter,
                              const DesignOptions &options, ThreadPool &pool,
                              const Control &control) {
    const DesignTarget everything;
    return design_targets(primers, templates, cost, filter, options,
                          std::span<const DesignTarget>(&everything, 1), pool,
                          control)
        .front();
}

} // namespace openprimer
