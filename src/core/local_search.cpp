#include "core/local_search.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <numeric>
#include <random>
#include <stdexcept>

namespace openprimer {

namespace {

constexpr double tolerance = 1e-12;

// The same cheap, deterministic number in [0, 1) for a candidate, whatever the
// number of threads.
double unit_noise(std::uint64_t seed, std::uint64_t iteration,
                  std::uint64_t candidate) {
    std::uint64_t x = seed ^ (iteration * 0x9E3779B97F4A7C15ULL) ^
                      (candidate * 0xBF58476D1CE4E5B9ULL);
    x ^= x >> 30;
    x *= 0xBF58476D1CE4E5B9ULL;
    x ^= x >> 27;
    x *= 0x94D049BB133111EBULL;
    x ^= x >> 31;
    return static_cast<double>(x >> 11) * 0x1.0p-53;
}

struct Score {
    std::size_t size = 0;
    double cost = 0;
    double quality = 0; // larger is better
};

// better than: size, then cost, then quality
bool better(const Score &a, const Score &b) {
    if (a.size != b.size) {
        return a.size < b.size;
    }
    if (std::abs(a.cost - b.cost) > tolerance) {
        return a.cost < b.cost;
    }
    return a.quality > b.quality + tolerance;
}

class Search {
public:
    Search(const CoverageMatrix &coverage, std::span<const double> cost,
           std::span<const std::uint8_t> allowed, const QualityFn &quality,
           const LocalSearchOptions &options)
        : coverage_(coverage), cost_(cost), allowed_(allowed),
          quality_(quality), options_(options) {}

    [[nodiscard]] std::size_t words() const {
        return coverage_.words_per_row();
    }

    [[nodiscard]] std::vector<std::uint64_t>
    union_of(const std::vector<std::size_t> &set) const {
        std::vector<std::uint64_t> bits(words(), 0);
        for (const std::size_t p : set) {
            const auto row = coverage_.row(p);
            for (std::size_t w = 0; w < bits.size(); ++w) {
                bits[w] |= row[w];
            }
        }
        return bits;
    }

    [[nodiscard]] static std::size_t
    count_bits(const std::vector<std::uint64_t> &bits) {
        std::size_t n = 0;
        for (const std::uint64_t word : bits) {
            n += static_cast<std::size_t>(std::popcount(word));
        }
        return n;
    }

    // how many primers of the set cover each template
    [[nodiscard]] std::vector<std::uint32_t>
    multiplicity(const std::vector<std::size_t> &set) const {
        std::vector<std::uint32_t> count(coverage_.templates(), 0);
        for (const std::size_t p : set) {
            for_each_bit(p, [&](std::size_t t) { ++count[t]; });
        }
        return count;
    }

    template <class F> void for_each_bit(std::size_t p, F &&body) const {
        const auto row = coverage_.row(p);
        for (std::size_t w = 0; w < row.size(); ++w) {
            for (std::uint64_t bits = row[w]; bits != 0; bits &= bits - 1) {
                body((w * 64) +
                     static_cast<std::size_t>(std::countr_zero(bits)));
            }
        }
    }

    // the whole rows of the primers of a set are read
    void decide_members(std::span<const std::size_t> set) const {
        if (options_.decide) {
            options_.decide(set, {});
        }
    }

    // drops the primers whose templates the others cover, the costliest first;
    // returns how many
    std::size_t prune(std::vector<std::size_t> &set) const {
        std::vector<std::uint32_t> count = multiplicity(set);
        std::vector<std::size_t> order(set.size());
        std::iota(order.begin(), order.end(), std::size_t{0});
        std::stable_sort(order.begin(), order.end(),
                         [&](std::size_t a, std::size_t b) {
                             return cost_[set[a]] > cost_[set[b]];
                         });
        std::vector<bool> removed(set.size(), false);
        std::size_t dropped = 0;
        for (const std::size_t k : order) {
            bool needed = false;
            for_each_bit(set[k], [&](std::size_t t) {
                needed = needed || count[t] == 1;
            });
            if (!needed) {
                for_each_bit(set[k], [&](std::size_t t) { --count[t]; });
                removed[k] = true;
                ++dropped;
            }
        }
        std::vector<std::size_t> kept;
        kept.reserve(set.size() - dropped);
        for (std::size_t k = 0; k < set.size(); ++k) {
            if (!removed[k]) {
                kept.push_back(set[k]);
            }
        }
        set = std::move(kept);
        return dropped;
    }

    // the best quality of each template, with that of one more primer
    void raise(std::vector<double> &best, std::size_t p) const {
        if (options_.prepare) {
            std::vector<std::uint32_t> all;
            for_each_bit(p, [&](std::size_t t) {
                all.push_back(static_cast<std::uint32_t>(t));
            });
            options_.prepare(p, all);
        }
        for_each_bit(p, [&](std::size_t t) {
            best[t] = std::max(best[t], quality_(p, t));
        });
    }

    [[nodiscard]] Score score(const std::vector<std::size_t> &set) const {
        Score s;
        s.size = set.size();
        for (const std::size_t p : set) {
            s.cost += cost_[p];
        }
        if (options_.beta > 0) {
            std::vector<double> best(coverage_.templates(), 0.0);
            for (const std::size_t p : set) {
                raise(best, p);
            }
            s.quality = std::accumulate(best.begin(), best.end(), 0.0);
        }
        return s;
    }

    [[nodiscard]] bool usable(std::size_t p) const {
        return (allowed_.empty() || allowed_[p] != 0) &&
               std::isfinite(cost_[p]);
    }

    // One pass of swaps; returns how many were made. A swap replaces a primer
    // by a candidate that covers every template only that primer covers, at
    // a lower cost or at the same cost with better binding.
    std::size_t swap_pass(std::vector<std::size_t> &set, ThreadPool &pool,
                          const Control &control) const {
        std::size_t swaps = 0;
        std::vector<std::size_t> order(set.size());
        std::iota(order.begin(), order.end(), std::size_t{0});
        std::stable_sort(order.begin(), order.end(),
                         [&](std::size_t a, std::size_t b) {
                             return cost_[set[a]] > cost_[set[b]];
                         });
        for (const std::size_t k : order) {
            const std::size_t current = set[k];
            std::vector<std::uint32_t> count = multiplicity(set);
            std::vector<std::uint64_t> unique(words(), 0);
            for_each_bit(current, [&](std::size_t t) {
                if (count[t] == 1) {
                    unique[t / 64] |= std::uint64_t{1} << (t % 64);
                }
            });
            const RequiredTemplates required(unique);
            std::vector<std::uint8_t> eligible(coverage_.primers(), 0);
            pool.parallel_for(
                coverage_.primers(), 512,
                [&](const Chunk &part) {
                    for (std::size_t c = part.begin; c < part.end; ++c) {
                        if (c == current || !usable(c) ||
                            cost_[c] > cost_[current] + tolerance) {
                            continue;
                        }
                        eligible[c] =
                            required.covered_by(coverage_.row(c)) ? 1 : 0;
                    }
                },
                control);
            if (options_.decide) {
                // a row is an upper bound: decide the ones that may qualify on
                // the templates they must cover, and ask them again
                std::vector<std::size_t> open;
                for (std::size_t c = 0; c < eligible.size(); ++c) {
                    if (eligible[c] != 0) {
                        open.push_back(c);
                    }
                }
                options_.decide(open, unique);
                for (const std::size_t c : open) {
                    eligible[c] = required.covered_by(coverage_.row(c)) ? 1 : 0;
                }
            }
            std::vector<std::size_t> in_set = set;
            std::sort(in_set.begin(), in_set.end());
            Score best = score(set);
            std::size_t choice = current;
            std::vector<double> others; // best qualities without member k
            std::vector<double> scratch;
            for (std::size_t c = 0; c < eligible.size(); ++c) {
                if (eligible[c] == 0 ||
                    std::binary_search(in_set.begin(), in_set.end(), c)) {
                    continue;
                }
                Score s;
                s.size = set.size();
                for (std::size_t m = 0; m < set.size(); ++m) {
                    s.cost += cost_[m == k ? c : set[m]];
                }
                // a costlier set is not better, whatever its quality
                if (s.cost - best.cost > tolerance) {
                    continue;
                }
                if (options_.beta > 0) {
                    if (others.empty()) {
                        others.assign(coverage_.templates(), 0.0);
                        for (std::size_t m = 0; m < set.size(); ++m) {
                            if (m != k) {
                                raise(others, set[m]);
                            }
                        }
                    }
                    scratch = others;
                    raise(scratch, c);
                    s.quality =
                        std::accumulate(scratch.begin(), scratch.end(), 0.0);
                }
                if (better(s, best)) {
                    best = s;
                    choice = c;
                }
            }
            if (choice != current) {
                decide_members(std::span(&choice, 1));
                set[k] = choice;
                ++swaps;
            }
        }
        return swaps;
    }

private:
    const CoverageMatrix &coverage_;
    std::span<const double> cost_;
    std::span<const std::uint8_t> allowed_;
    const QualityFn &quality_;
    const LocalSearchOptions &options_;
};

bool stopped(const Control &control) {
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

} // namespace

LocalSearchResult local_search(const CoverageMatrix &coverage,
                               std::span<const double> cost,
                               std::span<const std::uint8_t> allowed,
                               const QualityFn &quality,
                               std::span<const std::size_t> start,
                               const LocalSearchOptions &options,
                               ThreadPool &pool, const Control &control) {
    if (cost.size() != coverage.primers()) {
        throw std::invalid_argument("every candidate needs a cost");
    }
    if (!allowed.empty() && allowed.size() != coverage.primers()) {
        throw std::invalid_argument("every candidate needs a gate decision");
    }
    if (options.beta > 0 && !quality) {
        throw std::invalid_argument("a quality weight needs qualities");
    }
    if (!(options.remove_share > 0 && options.remove_share <= 1)) {
        throw std::invalid_argument("the share to remove must be in (0, 1]");
    }
    Search search(coverage, cost, allowed, quality, options);
    std::vector<std::size_t> current(start.begin(), start.end());
    for (const std::size_t p : current) {
        if (p >= coverage.primers() || !search.usable(p)) {
            throw std::invalid_argument(
                "the start set has a candidate that is not allowed");
        }
    }
    LocalSearchResult result;
    search.decide_members(current);
    const std::vector<std::uint64_t> original = search.union_of(current);
    result.dropped = search.prune(current);
    Score now = search.score(current);

    // weights for the refill: the cost as a factor, with noise on top
    std::vector<double> factor(coverage.primers(), 0.0);
    std::vector<double> plain(coverage.primers(), 0.0);
    for (std::size_t p = 0; p < plain.size(); ++p) {
        plain[p] = search.usable(p) ? std::exp(-cost[p]) : 0.0;
    }
    std::mt19937_64 rng(options.seed);
    for (std::size_t iteration = 0; iteration < options.max_iterations;
         ++iteration) {
        if (current.size() <= 1 || stopped(control)) {
            result.interrupted = current.size() > 1;
            break;
        }
        ++result.iterations;
        // remove a random part of the set
        std::vector<std::size_t> kept = current;
        // Fisher-Yates by hand: std::shuffle differs between the standard
        // libraries, and the same seed must give the same set everywhere
        for (std::size_t i = kept.size(); i > 1; --i) {
            std::swap(kept[i - 1], kept[rng() % i]);
        }
        const auto remove = std::max<std::size_t>(
            1, static_cast<std::size_t>(std::ceil(
                   options.remove_share * static_cast<double>(kept.size()))));
        kept.resize(kept.size() - std::min(remove, kept.size() - 1));
        const std::vector<std::uint64_t> already = search.union_of(kept);
        for (std::size_t p = 0; p < factor.size(); ++p) {
            factor[p] =
                search.usable(p)
                    ? plain[p] * (1 + (options.noise *
                                       unit_noise(options.seed, iteration, p)))
                    : 0.0;
        }
        GreedyOptions refill;
        refill.beta = options.beta;
        refill.already = already;
        refill.decide = options.decide;
        const GreedyResult filled = greedy_select(
            coverage, factor, allowed, quality, refill, pool, control);
        if (filled.stop == GreedyStop::interrupted) {
            result.interrupted = true;
            break;
        }
        std::vector<std::size_t> trial = kept;
        for (const GreedyPick &pick : filled.picks) {
            trial.push_back(pick.primer);
        }
        search.prune(trial);
        // what the set covered must stay covered
        const std::vector<std::uint64_t> covered = search.union_of(trial);
        bool whole = true;
        for (std::size_t w = 0; whole && w < covered.size(); ++w) {
            whole = (original[w] & ~covered[w]) == 0;
        }
        if (!whole) {
            continue;
        }
        const Score s = search.score(trial);
        if (better(s, now)) {
            ++result.improvements;
        }
        if (!better(now, s)) {
            current = std::move(trial);
            now = s;
        }
    }

    // swaps, until none is made
    for (std::size_t pass = 0; pass < 20 && !result.interrupted; ++pass) {
        std::size_t made = 0;
        try {
            made = search.swap_pass(current, pool, control);
        } catch (const Cancelled &) {
            result.interrupted = true;
        } catch (const TimedOut &) {
            result.interrupted = true;
        }
        if (result.interrupted) {
            break;
        }
        result.swaps += made;
        if (made == 0) {
            break;
        }
    }
    result.set = std::move(current);
    const std::vector<std::uint64_t> covered = search.union_of(result.set);
    result.covered = Search::count_bits(covered);
    const Score last = search.score(result.set);
    result.cost = last.cost;
    result.quality = last.quality;
    return result;
}

} // namespace openprimer
