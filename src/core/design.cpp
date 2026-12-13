#include "core/design.hpp"
#include "core/scan.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace openprimer {

DesignCoverage::DesignCoverage(std::span<const Primer> primers,
                               const TemplateSet &templates, SiteFilter filter,
                               const DesignOptions &options, ThreadPool &pool,
                               const Control &control)
    : primers_(primers), templates_(templates), filter_(std::move(filter)),
      rules_(options.rules), gate_(options.gate),
      conditions_(options.conditions), quality_(options.quality),
      energies_(std::make_shared<EnergyCache>()),
      coverage_(primers, templates, filter_, rules_, gate_, conditions_,
                energies_, pool, options.max_bytes, control),
      row_budget_(options.max_quality_bytes) {
    quality_.check();
}

void DesignCoverage::decide_all(ThreadPool &pool, const Control &control) {
    // a few candidates at a time: the list of their pairs takes memory
    constexpr std::size_t batch = 256;
    std::vector<std::size_t> some;
    for (std::size_t p = 0; p < primers_.size(); p += some.size()) {
        some.resize(std::min(batch, primers_.size() - p));
        std::iota(some.begin(), some.end(), p);
        coverage_.decide(some, {}, pool, control);
    }
}

DesignCoverage::QualityRow DesignCoverage::make_row(std::size_t primer) const {
    const auto bits = coverage().row(primer);
    QualityRow row;
    row.bits.assign(bits.begin(), bits.end());
    row.before.resize(bits.size());
    std::uint32_t count = 0;
    for (std::size_t w = 0; w < bits.size(); ++w) {
        row.before[w] = count;
        count += static_cast<std::uint32_t>(std::popcount(bits[w]));
    }
    row.values.assign(count, 0.0F);
    row.done.assign(count, 0);
    return row;
}

DesignCoverage::QualityRow &DesignCoverage::row_of(std::size_t primer) {
    auto found = rows_.find(primer);
    if (found == rows_.end()) {
        found = rows_.emplace(primer, make_row(primer)).first;
        const QualityRow &made = found->second;
        row_bytes_ += (made.bits.size() * sizeof(std::uint64_t)) +
                      (made.before.size() * sizeof(std::uint32_t)) +
                      (made.values.size() * sizeof(float)) + made.done.size();
    }
    return found->second;
}

void DesignCoverage::trim_rows() {
    if (row_bytes_ > row_budget_) {
        rows_.clear();
        row_bytes_ = 0;
        last_ = static_cast<std::size_t>(-1);
        last_row_ = nullptr;
    }
}

void DesignCoverage::fill_qualities(std::size_t primer, QualityRow &row,
                                    std::span<const std::uint32_t> wanted,
                                    ThreadPool &pool, const Control &control) {
    const auto &bits = row.bits;
    const auto position = [&](std::size_t t) {
        const std::uint64_t below = (std::uint64_t{1} << (t % 64)) - 1;
        return row.before[t / 64] +
               static_cast<std::size_t>(std::popcount(bits[t / 64] & below));
    };
    // the templates that are covered and have no value yet, in index order
    std::vector<std::uint32_t> todo;
    if (wanted.empty()) {
        for (std::size_t w = 0; w < bits.size(); ++w) {
            for (std::uint64_t left = bits[w]; left != 0; left &= left - 1) {
                const auto t = static_cast<std::uint32_t>(
                    (w * 64) +
                    static_cast<std::size_t>(std::countr_zero(left)));
                if (row.done[position(t)] == 0) {
                    todo.push_back(t);
                }
            }
        }
    } else {
        for (const std::uint32_t t : wanted) {
            if (((bits[t / 64] >> (t % 64)) & 1U) != 0 &&
                row.done[position(t)] == 0) {
                todo.push_back(t);
            }
        }
    }
    if (todo.empty()) {
        return;
    }
    const Primer &one = primers_[primer];
    BindingGate gate(std::span<const Primer>(&one, 1), templates_, conditions_,
                     gate_, pool.size(), energies_);
    // a degenerate candidate has a lower cutoff, and its ramp moves with it
    const QualityRules ramp =
        quality_.shifted(gate.cutoff(0) - gate_.max_free_energy);
    // the search numbers its only primer 0; the extra filter knows it by its
    // place among the candidates
    const SiteFilter filter = [&](unsigned worker, const Match &match) {
        if (!gate.passes(worker, match)) {
            return false;
        }
        Match among = match;
        among.primer = static_cast<std::uint32_t>(primer);
        return !filter_ || filter_(worker, among);
    };
    scan_templates(
        one, todo, templates_, rules_, pool,
        [&](unsigned worker, std::span<const Match> matches) {
            const Match *best = best_site(worker, matches, filter);
            if (best == nullptr) {
                return;
            }
            // each template has its own value, so no two threads share one
            const std::size_t t = best->template_index;
            const double energy =
                gate.energy(worker, *best, ramp.saturation);
            row.values[position(t)] = static_cast<float>(binding_quality(
                energy, static_cast<unsigned>(std::popcount(best->mismatches)),
                ramp));
        },
        control);
    // a template without a usable site stays 0
    for (const std::uint32_t t : todo) {
        row.done[position(t)] = 1;
    }
}

void DesignCoverage::prepare_qualities(std::size_t primer,
                                       std::span<const std::uint32_t> wanted,
                                       ThreadPool &pool,
                                       const Control &control) {
    if (primer >= primers_.size()) {
        throw std::invalid_argument("an unknown candidate");
    }
    if (wanted.empty()) {
        return;
    }
    // no row is in use between two preparations: the qualities of the last
    // candidate are asked for right after its own
    trim_rows();
    fill_qualities(primer, row_of(primer), wanted, pool, control);
}

// binding quality of a candidate on a template; the values of a candidate that
// were not prepared are computed for all its templates at once; 0 for a
// template it does not cover
double DesignCoverage::quality(std::size_t primer, std::size_t tmpl,
                               ThreadPool &pool, const Control &control) {
    // callers ask for a primer's templates one after another
    if (primer != last_) {
        last_row_ = &row_of(primer);
        last_ = primer;
    }
    // a pair that the gate rejects has no site below, so its value is 0 whether
    // it was decided before the row was made or not
    const std::uint64_t word = last_row_->bits[tmpl / 64];
    const std::uint64_t one_bit = std::uint64_t{1} << (tmpl % 64);
    if ((word & one_bit) == 0) {
        return 0;
    }
    const std::size_t at =
        last_row_->before[tmpl / 64] +
        static_cast<std::size_t>(std::popcount(word & (one_bit - 1)));
    if (last_row_->done[at] == 0) {
        fill_qualities(primer, *last_row_, {}, pool, control);
    }
    return last_row_->values[at];
}

void DesignCoverage::measure(DesignResult &result,
                             std::span<const double> cost) const {
    const std::size_t words = coverage().words_per_row();
    std::vector<std::uint64_t> bits(words, 0);
    for (const std::size_t p : result.set) {
        const auto row = coverage().row(p);
        for (std::size_t w = 0; w < words; ++w) {
            bits[w] |= row[w];
        }
    }
    result.covered.assign(templates_.size(), false);
    for (std::size_t t = 0; t < templates_.size(); ++t) {
        result.covered[t] = ((bits[t / 64] >> (t % 64)) & 1U) != 0;
    }
    result.cost = 0;
    for (const std::size_t p : result.set) {
        result.cost += cost[p];
    }
}

// what can be said about a set beyond that; this is the expensive part
void DesignCoverage::summarize(DesignResult &result,
                               std::span<const double> cost,
                               const SubsetOptions &subsets,
                               std::span<const std::uint8_t> allowed,
                               ThreadPool &pool, const Control &control) const {
    measure(result, cost);
    std::vector<std::uint64_t> bits(coverage().words_per_row(), 0);
    for (std::size_t t = 0; t < templates_.size(); ++t) {
        if (result.covered[t]) {
            bits[t / 64] |= std::uint64_t{1} << (t % 64);
        }
    }
    result.bound = independent_bound(coverage(), allowed, bits, pool, control);
    std::vector<double> merit(result.set.size());
    for (std::size_t k = 0; k < merit.size(); ++k) {
        merit[k] = -cost[result.set[k]];
    }
    result.subsets =
        best_subsets(coverage(), result.set, merit, subsets, control, &pool);
}

void DesignCoverage::check_set(std::span<const std::size_t> set) const {
    for (const std::size_t p : set) {
        if (p >= primers_.size()) {
            throw std::invalid_argument("the set has an unknown candidate");
        }
    }
}

std::vector<std::uint64_t>
DesignCoverage::covered_alone(std::span<const std::size_t> set,
                              std::size_t position) const {
    if (position >= set.size()) {
        throw std::invalid_argument("the set has no such primer");
    }
    const auto own = coverage().row(set[position]);
    std::vector<std::uint64_t> alone(own.begin(), own.end());
    for (std::size_t k = 0; k < set.size(); ++k) {
        if (k == position) {
            continue;
        }
        const auto other = coverage().row(set[k]);
        for (std::size_t w = 0; w < alone.size(); ++w) {
            alone[w] &= ~other[w];
        }
    }
    return alone;
}

Replacements DesignCoverage::replacements(std::span<const std::size_t> set,
                                          std::size_t position,
                                          std::span<const double> cost,
                                          std::span<const std::uint8_t> allowed,
                                          std::size_t limit, ThreadPool &pool,
                                          const Control &control) {
    if (cost.size() != primers_.size()) {
        throw std::invalid_argument("every candidate needs a cost");
    }
    if (!allowed.empty() && allowed.size() != primers_.size()) {
        throw std::invalid_argument(
            "'allowed' needs an entry for every candidate");
    }
    check_set(set);
    coverage_.decide(set, {}, pool, control);
    const std::vector<std::uint64_t> alone = covered_alone(set, position);
    const RequiredTemplates required(alone);
    Replacements out;
    out.needed = !required.empty();
    if (!out.needed) {
        return out;
    }
    std::vector<std::uint8_t> member(primers_.size(), 0);
    for (const std::size_t p : set) {
        member[p] = 1;
    }
    // the candidates that may cover what is required, decided on it, and then
    // on all templates: their count decides between equal costs
    std::vector<std::size_t> open;
    for (std::size_t p = 0; p < primers_.size(); ++p) {
        if (member[p] == 0 && (allowed.empty() || allowed[p] != 0) &&
            required.covered_by(coverage().row(p))) {
            open.push_back(p);
        }
    }
    coverage_.decide(open, alone, pool, control);
    std::erase_if(open, [&](std::size_t p) {
        return !required.covered_by(coverage().row(p));
    });
    // The cheapest first, among them those that cover most. A count is an upper
    // bound until the candidate is decided on all templates, so the candidates
    // are decided in that order until none of the rest could be among the best.
    std::vector<std::size_t> count(primers_.size(), 0);
    for (const std::size_t p : open) {
        count[p] = coverage().count(p);
    }
    const auto before = [&](std::size_t a, std::size_t b) {
        if (cost[a] != cost[b]) {
            return cost[a] < cost[b];
        }
        return count[a] != count[b] ? count[a] > count[b] : a < b;
    };
    std::sort(open.begin(), open.end(), before);
    constexpr std::size_t batch = 64;
    for (std::size_t at = 0; at < open.size() && limit > 0; at += batch) {
        // the counts of the rest are still upper bounds, and `open` is in
        // their order: if the first of them does not beat the last one kept,
        // none does
        if (out.candidates.size() == limit &&
            !before(open[at], out.candidates.back())) {
            break;
        }
        const std::span<const std::size_t> some(
            open.data() + at, std::min(batch, open.size() - at));
        coverage_.decide(some, {}, pool, control);
        for (const std::size_t p : some) {
            count[p] = coverage().count(p);
            out.candidates.insert(std::upper_bound(out.candidates.begin(),
                                                   out.candidates.end(), p,
                                                   before),
                                  p);
        }
        out.candidates.resize(std::min(limit, out.candidates.size()));
    }
    return out;
}

std::vector<double>
DesignCoverage::replacement_quality(std::span<const std::size_t> set,
                                    std::size_t position,
                                    std::span<const std::size_t> candidates,
                                    ThreadPool &pool, const Control &control) {
    check_set(set);
    coverage_.decide(set, {}, pool, control);
    const std::vector<std::uint64_t> alone = covered_alone(set, position);
    std::vector<double> out;
    out.reserve(candidates.size());
    for (const std::size_t p : candidates) {
        if (p >= primers_.size()) {
            throw std::invalid_argument("an unknown candidate");
        }
        double sum = 0;
        for (std::size_t w = 0; w < alone.size(); ++w) {
            for (std::uint64_t left = alone[w]; left != 0; left &= left - 1) {
                const std::size_t t =
                    (w * 64) + static_cast<std::size_t>(std::countr_zero(left));
                sum += quality(p, t, pool, control);
            }
        }
        out.push_back(sum);
    }
    return out;
}

DesignResult DesignCoverage::assess(std::span<const std::size_t> set,
                                    std::span<const double> cost,
                                    const SubsetOptions &subsets,
                                    std::span<const std::uint8_t> allowed,
                                    ThreadPool &pool, const Control &control) {
    if (cost.size() != primers_.size() ||
        std::any_of(set.begin(), set.end(),
                    [&](std::size_t p) { return p >= primers_.size(); })) {
        throw std::invalid_argument("the set does not fit the candidates");
    }
    coverage_.decide(set, {}, pool, control);
    DesignResult result;
    result.set.assign(set.begin(), set.end());
    result.gate_computed = coverage_.computed();
    summarize(result, cost, subsets, allowed, pool, control);
    return result;
}

std::vector<DesignResult>
DesignCoverage::select(std::span<const double> cost,
                       const DesignOptions &options,
                       std::span<const DesignTarget> targets, ThreadPool &pool,
                       const Control &control) {
    if (cost.size() != primers_.size()) {
        throw std::invalid_argument("every candidate needs a cost");
    }
    std::vector<double> factor(primers_.size());
    for (std::size_t p = 0; p < factor.size(); ++p) {
        factor[p] = std::exp(-cost[p]);
    }
    const QualityFn quality_of = [&](std::size_t p, std::size_t t) {
        return quality(p, t, pool, control);
    };
    const PrepareFn prepare = [&](std::size_t p,
                                  std::span<const std::uint32_t> wanted) {
        prepare_qualities(p, wanted, pool, control);
    };
    const DecideFn decide = [&](std::span<const std::size_t> some,
                                std::span<const std::uint64_t> wanted) {
        coverage_.decide(some, wanted, pool, control);
    };
    const std::size_t words = coverage().words_per_row();
    // templates that do not count are covered from the start
    std::vector<std::uint64_t> outside(words, 0);
    double required = options.required;
    if (!options.universe.empty()) {
        if (options.universe.size() != words) {
            throw std::invalid_argument("the universe does not fit");
        }
        std::size_t counted = 0;
        for (std::size_t t = 0; t < templates_.size(); ++t) {
            if (((options.universe[t / 64] >> (t % 64)) & 1U) != 0) {
                ++counted;
            } else {
                outside[t / 64] |= std::uint64_t{1} << (t % 64);
            }
        }
        const auto total = static_cast<double>(templates_.size());
        const auto inside = static_cast<double>(counted);
        required =
            counted == 0
                ? 1.0
                : ((total - inside) + (options.required * inside)) / total;
    }

    const bool may_search =
        options.local.max_iterations > 0 && options.required >= 1.0 &&
        options.max_primers == 0 && options.universe.empty();
    auto search = [&](DesignResult &result,
                      std::span<const std::uint8_t> allowed) {
        LocalSearchOptions local = options.local;
        local.beta = options.beta;
        local.prepare = prepare;
        local.decide = decide;
        result.local = local_search(coverage(), cost, allowed, quality_of,
                                    result.set, local, pool, control);
        result.set = result.local.set;
    };

    std::vector<DesignResult> results;
    results.reserve(targets.size());
    for (const DesignTarget &target : targets) {
        DesignResult result;
        const std::span<const std::uint8_t> allowed(target.allowed);
        GreedyOptions greedy;
        greedy.beta = options.beta;
        greedy.required = required;
        greedy.max_primers = options.max_primers;
        greedy.already = outside;
        greedy.prepare = prepare;
        greedy.decide = decide;
        const GreedyResult picked = greedy_select(
            coverage(), factor, allowed, quality_of, greedy, pool, control);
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
        if (options.search_best_only) {
            measure(result, cost);
        } else {
            summarize(result, cost, options.subsets, allowed, pool, control);
        }
        result.gate_computed = coverage_.computed();
        results.push_back(std::move(result));
    }
    if (options.search_best_only && !results.empty()) {
        // the local search, the bound and the subsets are for the best only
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
        const std::span<const std::uint8_t> allowed(targets[best].allowed);
        if (may_search && chosen.set.size() > 1 &&
            chosen.stop != GreedyStop::interrupted) {
            search(chosen, allowed);
        }
        summarize(chosen, cost, options.subsets, allowed, pool, control);
        chosen.gate_computed = coverage_.computed();
    }
    return results;
}

std::vector<DesignResult>
design_targets(std::span<const Primer> primers, const TemplateSet &templates,
               std::span<const double> cost, const SiteFilter &filter,
               const DesignOptions &options,
               std::span<const DesignTarget> targets, ThreadPool &pool,
               const Control &control) {
    if (cost.size() != primers.size()) {
        throw std::invalid_argument("every candidate needs a cost");
    }
    DesignCoverage coverage(primers, templates, filter, options, pool, control);
    return coverage.select(cost, options, targets, pool, control);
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
