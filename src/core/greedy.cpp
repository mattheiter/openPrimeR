#include "core/greedy.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <queue>
#include <stdexcept>

namespace openprimer {

namespace {

// How many bits of `row` are not set in `covered`. The greedy search asks this
// for one candidate after the other, on one thread. The default build has no
// popcnt instruction (the package is portable), so there is a second version of
// the loop for x86 processors that have it, chosen at run time.
#if defined(__GNUC__) && defined(__x86_64__)
#define OPENPRIMER_GREEDY_POPCNT
#define OPENPRIMER_GREEDY_INLINE __attribute__((always_inline)) inline
#else
#define OPENPRIMER_GREEDY_INLINE inline
#endif

OPENPRIMER_GREEDY_INLINE std::size_t
count_uncovered(std::span<const std::uint64_t> row,
                std::span<const std::uint64_t> covered) {
    std::size_t count = 0;
    for (std::size_t w = 0; w < row.size(); ++w) {
        count += static_cast<std::size_t>(std::popcount(row[w] & ~covered[w]));
    }
    return count;
}

#ifdef OPENPRIMER_GREEDY_POPCNT
__attribute__((target("popcnt"), flatten)) std::size_t
count_uncovered_popcnt(std::span<const std::uint64_t> row,
                       std::span<const std::uint64_t> covered) {
    return count_uncovered(row, covered);
}
#endif

std::size_t uncovered_count(std::span<const std::uint64_t> row,
                            std::span<const std::uint64_t> covered) {
#ifdef OPENPRIMER_GREEDY_POPCNT
    static const bool popcnt = __builtin_cpu_supports("popcnt") != 0;
    if (popcnt) {
        return count_uncovered_popcnt(row, covered);
    }
#endif
    return count_uncovered(row, covered);
}

struct Entry {
    double bound;
    std::size_t index;
};

// the larger bound first, then the lower index
struct Later {
    bool operator()(const Entry &a, const Entry &b) const {
        return a.bound < b.bound || (a.bound == b.bound && a.index > b.index);
    }
};

bool wins(double gain, std::size_t index, const Entry &other) {
    return gain > other.bound || (gain == other.bound && index < other.index);
}

// room for rounding in the bound of a gain made of weights up to 1 + beta
constexpr double slack = 1 + 1e-12;

class Selection {
public:
    Selection(const CoverageMatrix &coverage, std::span<const double> factor,
              const QualityFn &quality, const GreedyOptions &options)
        : coverage_(coverage), factor_(factor), quality_(quality),
          options_(options),
          covered_(coverage.words_per_row(), std::uint64_t{0}) {
        if (!options.already.empty()) {
            if (options.already.size() != covered_.size()) {
                throw std::invalid_argument(
                    "the templates covered already do not fit the coverage");
            }
            std::copy(options.already.begin(), options.already.end(),
                      covered_.begin());
        }
    }

    // the number of templates the candidate would newly cover
    [[nodiscard]] std::size_t new_count(std::size_t primer) const {
        return uncovered_count(coverage_.row(primer), covered_);
    }

    // what the count of new templates bounds the gain by
    [[nodiscard]] double bound(std::size_t primer, std::size_t count) const {
        const double weight = options_.beta > 0 ? 1 + options_.beta : 1;
        return factor_[primer] * weight * static_cast<double>(count) * slack;
    }

    // the exact gain; the sum runs over the templates in index order
    [[nodiscard]] double gain(std::size_t primer, std::size_t count) {
        if (options_.beta <= 0) {
            return factor_[primer] * static_cast<double>(count);
        }
        const auto row = coverage_.row(primer);
        if (options_.prepare) {
            // the qualities of the templates that are new, together
            fresh_.clear();
            for (std::size_t w = 0; w < row.size(); ++w) {
                for (std::uint64_t bits = row[w] & ~covered_[w]; bits != 0;
                     bits &= bits - 1) {
                    fresh_.push_back(static_cast<std::uint32_t>(
                        (w * 64) +
                        static_cast<std::size_t>(std::countr_zero(bits))));
                }
            }
            options_.prepare(primer, fresh_);
        }
        double sum = 0;
        for (std::size_t w = 0; w < row.size(); ++w) {
            for (std::uint64_t bits = row[w] & ~covered_[w]; bits != 0;
                 bits &= bits - 1) {
                const std::size_t tmpl =
                    (w * 64) + static_cast<std::size_t>(std::countr_zero(bits));
                sum += 1 + (options_.beta * quality_(primer, tmpl));
            }
        }
        ++evaluations_;
        return factor_[primer] * sum;
    }

    void cover(std::size_t primer) {
        const auto row = coverage_.row(primer);
        for (std::size_t w = 0; w < row.size(); ++w) {
            covered_[w] |= row[w];
        }
    }

    [[nodiscard]] std::size_t covered_count() const {
        std::size_t count = 0;
        for (const std::uint64_t word : covered_) {
            count += static_cast<std::size_t>(std::popcount(word));
        }
        return count;
    }

    // makes the row exact on the templates that are not covered yet
    void decide_new(std::size_t primer) {
        uncovered_.resize(covered_.size());
        for (std::size_t w = 0; w < covered_.size(); ++w) {
            uncovered_[w] = ~covered_[w];
        }
        options_.decide(std::span(&primer, 1), uncovered_);
    }

    [[nodiscard]] const std::vector<std::uint64_t> &covered() const {
        return covered_;
    }
    [[nodiscard]] std::size_t evaluations() const { return evaluations_; }

private:
    const CoverageMatrix &coverage_;
    std::span<const double> factor_;
    const QualityFn &quality_;
    std::vector<std::uint32_t> fresh_;
    const GreedyOptions &options_;
    std::vector<std::uint64_t> covered_;
    std::vector<std::uint64_t> uncovered_;
    std::size_t evaluations_ = 0;
};

// whether the caller wants the selection to stop
bool interrupted(const Control &control) {
    try {
        if (control.cancel != nullptr && control.cancel->cancelled()) {
            return true;
        }
        if (control.deadline && Clock::now() >= *control.deadline) {
            return true;
        }
        if (control.poll) {
            control.poll();
        }
    } catch (const Cancelled &) {
        return true;
    } catch (const TimedOut &) {
        return true;
    }
    return false;
}

// The templates that some usable candidate covers, on a coverage that is
// decided on demand: `covered` is known to be, every other template only as far
// as needed. The candidates are decided in batches of a fixed size, so that
// what is decided does not depend on the threads.
std::size_t count_coverable(const CoverageMatrix &coverage,
                            const std::function<bool(std::size_t)> &usable,
                            std::vector<std::uint64_t> confirmed,
                            const DecideFn &decide) {
    constexpr std::size_t batch_size = 64;
    const std::size_t words = coverage.words_per_row();
    std::vector<std::uint64_t> open(words);
    std::vector<std::size_t> batch;
    auto flush = [&] {
        for (std::size_t w = 0; w < words; ++w) {
            open[w] = ~confirmed[w];
        }
        decide(batch, open);
        for (const std::size_t p : batch) {
            const auto row = coverage.row(p);
            for (std::size_t w = 0; w < words; ++w) {
                confirmed[w] |= row[w];
            }
        }
        batch.clear();
    };
    for (std::size_t p = 0; p < coverage.primers(); ++p) {
        if (!usable(p)) {
            continue;
        }
        const auto row = coverage.row(p);
        for (std::size_t w = 0; w < words; ++w) {
            if ((row[w] & ~confirmed[w]) != 0) {
                batch.push_back(p);
                break;
            }
        }
        if (batch.size() == batch_size) {
            flush();
        }
    }
    if (!batch.empty()) {
        flush();
    }
    std::size_t count = 0;
    for (const std::uint64_t word : confirmed) {
        count += static_cast<std::size_t>(std::popcount(word));
    }
    return count;
}

} // namespace

GreedyResult greedy_select(const CoverageMatrix &coverage,
                           std::span<const double> factor,
                           std::span<const std::uint8_t> allowed,
                           const QualityFn &quality,
                           const GreedyOptions &options, ThreadPool &pool,
                           const Control &control) {
    const std::size_t primers = coverage.primers();
    const std::size_t templates = coverage.templates();
    if (factor.size() != primers) {
        throw std::invalid_argument("every candidate needs a weight");
    }
    if (!allowed.empty() && allowed.size() != primers) {
        throw std::invalid_argument("every candidate needs a gate decision");
    }
    if (options.beta > 0 && !quality) {
        throw std::invalid_argument("a quality weight needs qualities");
    }
    if (!(options.required >= 0 && options.required <= 1)) {
        throw std::invalid_argument("the required share must be in [0, 1]");
    }
    auto usable = [&](std::size_t p) {
        return (allowed.empty() || allowed[p] != 0) && factor[p] > 0;
    };

    GreedyResult result;
    Selection selection(coverage, factor, quality, options);

    // The first bounds, and what the allowed candidates can cover at all. A
    // candidate that adds nothing to what is covered already is never queued:
    // when little is left to cover, as in the local search, most add nothing.
    std::vector<std::size_t> count(primers, 0);
    pool.parallel_for(
        primers, 256,
        [&](const Chunk &part) {
            for (std::size_t p = part.begin; p < part.end; ++p) {
                count[p] = usable(p) ? selection.new_count(p) : 0;
            }
        },
        control);
    std::vector<std::uint64_t> reachable(coverage.words_per_row(), 0);
    std::priority_queue<Entry, std::vector<Entry>, Later> queue;
    std::vector<Entry> entries;
    entries.reserve(primers);
    for (std::size_t p = 0; p < primers; ++p) {
        if (count[p] == 0) {
            continue;
        }
        const auto row = coverage.row(p);
        for (std::size_t w = 0; w < row.size(); ++w) {
            reachable[w] |= row[w];
        }
        entries.push_back({selection.bound(p, count[p]), p});
    }
    queue = std::priority_queue<Entry, std::vector<Entry>, Later>(
        Later{}, std::move(entries));
    for (std::size_t w = 0; w < reachable.size(); ++w) {
        if (!options.already.empty()) {
            reachable[w] |= options.already[w];
        }
        const std::uint64_t word = reachable[w];
        result.coverable += static_cast<std::size_t>(std::popcount(word));
    }

    // a share such as 0.55 of 100 templates is 55.000000000000007 as a double:
    // the count that meets it is the next whole number above the product
    // less a rounding error
    const auto wanted = static_cast<std::size_t>(std::max(
        0.0,
        std::ceil((options.required * static_cast<double>(templates)) - 1e-9)));
    std::size_t covered_total = selection.covered_count();
    result.stop = GreedyStop::complete;
    auto finish = [&] {
        result.covered.assign(templates, false);
        for (std::size_t t = 0; t < templates; ++t) {
            result.covered[t] =
                ((selection.covered()[t / 64] >> (t % 64)) & 1U) != 0;
        }
        result.evaluations = selection.evaluations();
    };

    // with a coverage that is decided on demand, `coverable` is an upper bound
    // until it is counted
    bool counted = !options.decide;
    auto count_exactly = [&] {
        if (!counted) {
            result.coverable = count_coverable(
                coverage, usable, selection.covered(), options.decide);
            counted = true;
        }
    };

    std::size_t steps = 0;
    while (true) {
        if (options.required < 1.0 && !result.picks.empty() &&
            covered_total >= wanted) {
            result.stop = GreedyStop::target;
            break;
        }
        if (options.required == 0.0) {
            result.stop = GreedyStop::target;
            break;
        }
        if (options.max_primers != 0 &&
            result.picks.size() >= options.max_primers) {
            try {
                count_exactly();
            } catch (const Cancelled &) {
                result.stop = GreedyStop::interrupted;
                break;
            } catch (const TimedOut &) {
                result.stop = GreedyStop::interrupted;
                break;
            }
            result.stop = covered_total >= result.coverable
                              ? GreedyStop::complete
                              : GreedyStop::max_primers;
            break;
        }
        if (++steps % 16 == 0 && interrupted(control)) {
            result.stop = GreedyStop::interrupted;
            break;
        }

        std::size_t best = 0;
        double best_gain = 0;
        std::size_t best_count = 0;
        bool found = false;
        auto step = [&] {
            if (options.exhaustive) {
                std::vector<Entry> kept;
                while (!queue.empty()) {
                    const Entry entry = queue.top();
                    queue.pop();
                    if (options.decide &&
                        selection.new_count(entry.index) != 0) {
                        selection.decide_new(entry.index);
                    }
                    const std::size_t now = selection.new_count(entry.index);
                    if (now == 0) {
                        continue;
                    }
                    kept.push_back(entry);
                    const double g = selection.gain(entry.index, now);
                    if (!found || g > best_gain ||
                        (g == best_gain && entry.index < best)) {
                        best = entry.index;
                        best_gain = g;
                        best_count = now;
                        found = true;
                    }
                }
                for (const Entry &entry : kept) {
                    if (entry.index != best || !found) {
                        queue.push(entry);
                    }
                }
            } else {
                while (!queue.empty()) {
                    const Entry top = queue.top();
                    queue.pop();
                    std::size_t now = selection.new_count(top.index);
                    if (now == 0) {
                        continue;
                    }
                    double cheap = selection.bound(top.index, now);
                    if (!queue.empty() &&
                        !wins(cheap, top.index, queue.top())) {
                        queue.push({cheap, top.index});
                        continue;
                    }
                    if (options.decide) {
                        selection.decide_new(top.index);
                        now = selection.new_count(top.index);
                        if (now == 0) {
                            continue;
                        }
                        cheap = selection.bound(top.index, now);
                        if (!queue.empty() &&
                            !wins(cheap, top.index, queue.top())) {
                            queue.push({cheap, top.index});
                            continue;
                        }
                    }
                    const double g = selection.gain(top.index, now);
                    if (queue.empty() || wins(g, top.index, queue.top())) {
                        best = top.index;
                        best_gain = g;
                        best_count = now;
                        found = true;
                        break;
                    }
                    queue.push({g, top.index});
                }
            }
            // the whole row of a pick is read from here on
            if (found && options.decide) {
                options.decide(std::span(&best, 1), {});
            }
        };
        try {
            step();
        } catch (const Cancelled &) {
            result.stop = GreedyStop::interrupted;
            break;
        } catch (const TimedOut &) {
            result.stop = GreedyStop::interrupted;
            break;
        }
        if (!found) {
            // every candidate that might add a template was decided on it
            result.stop = GreedyStop::complete;
            result.coverable = covered_total;
            counted = true;
            break;
        }
        selection.cover(best);
        covered_total = selection.covered_count();
        result.picks.push_back({best, best_gain, best_count, covered_total});
    }
    if (result.stop == GreedyStop::target) {
        try {
            count_exactly();
        } catch (const Cancelled &) {
            result.stop = GreedyStop::interrupted;
        } catch (const TimedOut &) {
            result.stop = GreedyStop::interrupted;
        }
    }
    finish();
    return result;
}

} // namespace openprimer
