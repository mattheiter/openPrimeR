#include "core/feasibility.hpp"

#include <algorithm>
#include <bit>
#include <numeric>
#include <stdexcept>

namespace openprimer {

namespace {

bool bit(std::span<const std::uint64_t> row, std::size_t t) {
    return ((row[t / 64] >> (t % 64)) & 1U) != 0;
}

std::size_t popcount(std::span<const std::uint64_t> bits) {
    std::size_t n = 0;
    for (const std::uint64_t word : bits) {
        n += static_cast<std::size_t>(std::popcount(word));
    }
    return n;
}

} // namespace

IndependentBound independent_bound(const CoverageMatrix &coverage,
                                   std::span<const std::uint8_t> allowed,
                                   std::span<const std::uint64_t> universe,
                                   ThreadPool &pool, const Control &control) {
    const std::size_t primers = coverage.primers();
    const std::size_t templates = coverage.templates();
    const std::size_t words = coverage.words_per_row();
    if (!allowed.empty() && allowed.size() != primers) {
        throw std::invalid_argument("every candidate needs a gate decision");
    }
    if (!universe.empty() && universe.size() != words) {
        throw std::invalid_argument("the universe does not fit the coverage");
    }
    auto usable = [&](std::size_t p) {
        return allowed.empty() || allowed[p] != 0;
    };
    auto wanted = [&](std::size_t t) {
        return universe.empty() || bit(universe, t);
    };
    // the number of allowed candidates that cover each template
    std::vector<std::size_t> degree(templates, 0);
    const unsigned workers = pool.size();
    std::vector<std::vector<std::size_t>> partial(
        workers, std::vector<std::size_t>(templates, 0));
    pool.parallel_for(
        primers, 512,
        [&](const Chunk &part) {
            auto &mine = partial[part.worker];
            for (std::size_t p = part.begin; p < part.end; ++p) {
                if (!usable(p)) {
                    continue;
                }
                const auto row = coverage.row(p);
                for (std::size_t w = 0; w < words; ++w) {
                    for (std::uint64_t bits = row[w]; bits != 0;
                         bits &= bits - 1) {
                        ++mine[(w * 64) + static_cast<std::size_t>(
                                              std::countr_zero(bits))];
                    }
                }
            }
        },
        control);
    for (const auto &mine : partial) {
        for (std::size_t t = 0; t < templates; ++t) {
            degree[t] += mine[t];
        }
    }
    std::vector<std::size_t> order;
    for (std::size_t t = 0; t < templates; ++t) {
        if (wanted(t) && degree[t] > 0) {
            order.push_back(t);
        }
    }
    std::stable_sort(
        order.begin(), order.end(),
        [&](std::size_t a, std::size_t b) { return degree[a] < degree[b]; });
    IndependentBound bound;
    std::vector<std::uint64_t> blocked(words, 0);
    for (const std::size_t t : order) {
        if (bit(blocked, t)) {
            continue;
        }
        bound.templates.push_back(t);
        // everything that shares an allowed candidate with t
        std::vector<std::vector<std::uint64_t>> partial_or(
            workers, std::vector<std::uint64_t>(words, 0));
        pool.parallel_for(
            primers, 2048,
            [&](const Chunk &part) {
                auto &mine = partial_or[part.worker];
                for (std::size_t p = part.begin; p < part.end; ++p) {
                    if (!usable(p) || !coverage.covers(p, t)) {
                        continue;
                    }
                    const auto row = coverage.row(p);
                    for (std::size_t w = 0; w < words; ++w) {
                        mine[w] |= row[w];
                    }
                }
            },
            control);
        for (const auto &mine : partial_or) {
            for (std::size_t w = 0; w < words; ++w) {
                blocked[w] |= mine[w];
            }
        }
    }
    bound.size = bound.templates.size();
    return bound;
}

namespace {

struct Best {
    std::size_t covered = 0;
    double merit = 0;
    std::vector<std::size_t> members;
    bool filled = false;
};

bool improves(std::size_t covered, double merit, const Best &best) {
    return !best.filled || covered > best.covered ||
           (covered == best.covered && merit > best.merit + 1e-12);
}

class Exact {
public:
    Exact(const CoverageMatrix &coverage, std::span<const std::size_t> set,
          std::span<const double> merit, const Control &control)
        : coverage_(coverage), set_(set), merit_(merit), control_(control),
          best_(set.size() + 1), chosen_(set.size()) {
        union_.assign(set.size() + 1,
                      std::vector<std::uint64_t>(coverage.words_per_row(), 0));
    }

    void run() { visit(0, 0, 0.0); }
    [[nodiscard]] const std::vector<Best> &best() const { return best_; }

private:
    void visit(std::size_t index, std::size_t depth, double merit) {
        if ((++nodes_ & 0xFFFF) == 0 && control_.poll) {
            control_.poll();
        }
        if (depth > 0) {
            const std::size_t covered = popcount(union_[depth]);
            if (improves(covered, merit, best_[depth])) {
                best_[depth] = {
                    covered,
                    merit,
                    {chosen_.begin(),
                     chosen_.begin() + static_cast<std::ptrdiff_t>(depth)},
                    true};
            }
        }
        for (std::size_t next = index; next < set_.size(); ++next) {
            const auto row = coverage_.row(set_[next]);
            for (std::size_t w = 0; w < row.size(); ++w) {
                union_[depth + 1][w] = union_[depth][w] | row[w];
            }
            chosen_[depth] = next;
            visit(next + 1, depth + 1,
                  merit + (merit_.empty() ? 0.0 : merit_[next]));
        }
    }

    const CoverageMatrix &coverage_;
    std::span<const std::size_t> set_;
    std::span<const double> merit_;
    const Control &control_;
    std::vector<Best> best_;
    std::vector<std::size_t> chosen_;
    std::vector<std::vector<std::uint64_t>> union_;
    std::size_t nodes_ = 0;
};

// the number of templates and the merit of a subset given by positions
Best evaluate(const CoverageMatrix &coverage, std::span<const std::size_t> set,
              std::span<const double> merit,
              const std::vector<std::size_t> &positions) {
    std::vector<std::uint64_t> bits(coverage.words_per_row(), 0);
    double total = 0;
    for (const std::size_t k : positions) {
        const auto row = coverage.row(set[k]);
        for (std::size_t w = 0; w < bits.size(); ++w) {
            bits[w] |= row[w];
        }
        total += merit.empty() ? 0.0 : merit[k];
    }
    return {popcount(bits), total, positions, true};
}

// greedy by coverage then merit, followed by single swaps while they help
Best heuristic(const CoverageMatrix &coverage, std::span<const std::size_t> set,
               std::span<const double> merit, std::size_t size) {
    std::vector<std::size_t> chosen;
    std::vector<std::uint64_t> bits(coverage.words_per_row(), 0);
    std::vector<bool> used(set.size(), false);
    for (std::size_t step = 0; step < size; ++step) {
        std::size_t pick = set.size();
        std::size_t pick_gain = 0;
        double pick_merit = 0;
        for (std::size_t k = 0; k < set.size(); ++k) {
            if (used[k]) {
                continue;
            }
            const auto row = coverage.row(set[k]);
            std::size_t gain = 0;
            for (std::size_t w = 0; w < bits.size(); ++w) {
                gain +=
                    static_cast<std::size_t>(std::popcount(row[w] & ~bits[w]));
            }
            const double m = merit.empty() ? 0.0 : merit[k];
            if (pick == set.size() || gain > pick_gain ||
                (gain == pick_gain && m > pick_merit)) {
                pick = k;
                pick_gain = gain;
                pick_merit = m;
            }
        }
        used[pick] = true;
        chosen.push_back(pick);
        const auto row = coverage.row(set[pick]);
        for (std::size_t w = 0; w < bits.size(); ++w) {
            bits[w] |= row[w];
        }
    }
    Best best = evaluate(coverage, set, merit, chosen);
    bool changed = true;
    while (changed) {
        changed = false;
        for (std::size_t slot = 0; slot < chosen.size(); ++slot) {
            for (std::size_t k = 0; k < set.size(); ++k) {
                if (used[k]) {
                    continue;
                }
                std::vector<std::size_t> trial = chosen;
                trial[slot] = k;
                const Best now = evaluate(coverage, set, merit, trial);
                if (improves(now.covered, now.merit, best)) {
                    used[chosen[slot]] = false;
                    used[k] = true;
                    chosen = trial;
                    best = now;
                    changed = true;
                }
            }
        }
    }
    std::sort(best.members.begin(), best.members.end());
    return best;
}

} // namespace

std::vector<SubsetResult> best_subsets(const CoverageMatrix &coverage,
                                       std::span<const std::size_t> set,
                                       std::span<const double> merit,
                                       const SubsetOptions &options,
                                       const Control &control) {
    if (!merit.empty() && merit.size() != set.size()) {
        throw std::invalid_argument("every member of the set needs a merit");
    }
    for (const std::size_t p : set) {
        if (p >= coverage.primers()) {
            throw std::invalid_argument("the set has an unknown candidate");
        }
    }
    std::vector<SubsetResult> out;
    out.reserve(set.size());
    const bool exact = set.size() <= options.exact_limit;
    std::vector<Best> found;
    if (exact) {
        Exact search(coverage, set, merit, control);
        search.run();
        found = search.best();
    } else {
        found.resize(set.size() + 1);
        for (std::size_t size = 1; size <= set.size(); ++size) {
            found[size] = heuristic(coverage, set, merit, size);
        }
    }
    for (std::size_t size = 1; size <= set.size(); ++size) {
        SubsetResult one;
        one.size = size;
        one.covered = found[size].covered;
        one.merit = found[size].merit;
        one.exact = exact;
        for (const std::size_t k : found[size].members) {
            one.members.push_back(set[k]);
        }
        out.push_back(std::move(one));
    }
    return out;
}

Unreached explain_uncovered(const CoverageMatrix &coverage,
                            std::span<const std::int32_t> reason,
                            std::size_t reasons,
                            std::span<const std::uint64_t> covered) {
    const std::size_t primers = coverage.primers();
    const std::size_t templates = coverage.templates();
    if (reason.size() != primers) {
        throw std::invalid_argument("every candidate needs a reason");
    }
    if (covered.size() != coverage.words_per_row()) {
        throw std::invalid_argument("the covered templates do not fit");
    }
    Unreached result;
    result.why.assign(templates, Why::no_candidate);
    result.top_reason.assign(templates, -1);
    result.unlocked.assign(reasons, 0);
    std::vector<bool> allowed_cover(templates, false);
    std::vector<std::vector<std::size_t>> by_reason(
        reasons, std::vector<std::size_t>(templates, 0));
    for (std::size_t p = 0; p < primers; ++p) {
        const auto row = coverage.row(p);
        const std::int32_t r = reason[p];
        if (r >= static_cast<std::int32_t>(reasons)) {
            throw std::invalid_argument("a reason is out of range");
        }
        for (std::size_t w = 0; w < row.size(); ++w) {
            for (std::uint64_t bits = row[w]; bits != 0; bits &= bits - 1) {
                const std::size_t t =
                    (w * 64) + static_cast<std::size_t>(std::countr_zero(bits));
                if (r < 0) {
                    allowed_cover[t] = true;
                } else {
                    ++by_reason[static_cast<std::size_t>(r)][t];
                    if (result.why[t] == Why::no_candidate) {
                        result.why[t] = Why::rejected;
                    }
                }
            }
        }
    }
    for (std::size_t t = 0; t < templates; ++t) {
        if (bit(covered, t)) {
            result.why[t] = Why::covered;
            continue;
        }
        if (allowed_cover[t]) {
            result.why[t] = Why::not_selected;
            continue;
        }
        if (result.why[t] == Why::rejected) {
            std::size_t most = 0;
            for (std::size_t r = 0; r < reasons; ++r) {
                if (by_reason[r][t] > most) {
                    most = by_reason[r][t];
                    result.top_reason[t] = static_cast<std::int32_t>(r);
                }
                if (by_reason[r][t] > 0) {
                    ++result.unlocked[r];
                }
            }
        }
    }
    return result;
}

} // namespace openprimer
