// Lower bound, best subsets and the reasons for uncovered templates.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

#include "core/coverage.hpp"
#include "core/execution.hpp"
#include "core/feasibility.hpp"
#include "core/greedy.hpp"
#include "doctest/doctest.h"

using openprimer::CoverageMatrix;
using openprimer::ThreadPool;
using openprimer::Why;

namespace {

CoverageMatrix random_coverage(std::size_t primers, std::size_t templates,
                               double density, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> unit(0, 1);
    CoverageMatrix coverage(primers, templates, std::size_t{1} << 28);
    for (std::size_t p = 0; p < primers; ++p) {
        for (std::size_t t = 0; t < templates; ++t) {
            if (unit(rng) < density) {
                coverage.set(p, t);
            }
        }
    }
    return coverage;
}

std::size_t greedy_size(const CoverageMatrix &coverage) {
    ThreadPool pool(1);
    const std::vector<double> factor(coverage.primers(), 1.0);
    return openprimer::greedy_select(coverage, factor, {}, {},
                                     openprimer::GreedyOptions{}, pool)
        .picks.size();
}

// the fewest primers that cover everything coverable, by brute force
std::size_t optimum(const CoverageMatrix &coverage) {
    const std::size_t n = coverage.primers();
    std::vector<bool> reachable(coverage.templates(), false);
    for (std::size_t p = 0; p < n; ++p) {
        for (std::size_t t = 0; t < coverage.templates(); ++t) {
            if (coverage.covers(p, t)) {
                reachable[t] = true;
            }
        }
    }
    std::size_t best = n;
    for (std::uint32_t mask = 1; mask < (1U << n); ++mask) {
        const auto size = static_cast<std::size_t>(std::popcount(mask));
        if (size >= best) {
            continue;
        }
        bool all = true;
        for (std::size_t t = 0; all && t < coverage.templates(); ++t) {
            if (!reachable[t]) {
                continue;
            }
            bool hit = false;
            for (std::size_t p = 0; !hit && p < n; ++p) {
                hit = ((mask >> p) & 1U) != 0 && coverage.covers(p, t);
            }
            all = hit;
        }
        if (all) {
            best = size;
        }
    }
    return best;
}

} // namespace

TEST_CASE("templates that share no candidate each need a primer") {
    CoverageMatrix coverage(4, 6, 1 << 20);
    coverage.set(0, 0);
    coverage.set(0, 1);
    coverage.set(1, 2);
    coverage.set(1, 3);
    coverage.set(2, 4);
    coverage.set(3, 5);
    coverage.set(3, 0);
    ThreadPool pool(2);
    const auto bound = openprimer::independent_bound(coverage, {}, {}, pool);
    // 1 and 5 share no candidate, nor does either with 2 or 4, nor 2 with 4
    CHECK(bound.size == 4);
    // no two of the templates share a candidate
    for (std::size_t a : bound.templates) {
        for (std::size_t b : bound.templates) {
            if (a == b) {
                continue;
            }
            for (std::size_t p = 0; p < 4; ++p) {
                CHECK_FALSE((coverage.covers(p, a) && coverage.covers(p, b)));
            }
        }
    }
}

TEST_CASE("the lower bound is never above the optimum or the greedy set") {
    for (unsigned seed = 1; seed <= 20; ++seed) {
        const CoverageMatrix coverage = random_coverage(10, 24, 0.15, seed);
        ThreadPool pool(1);
        const auto bound =
            openprimer::independent_bound(coverage, {}, {}, pool);
        CHECK(bound.size <= optimum(coverage));
        CHECK(optimum(coverage) <= greedy_size(coverage));
    }
}

TEST_CASE(
    "rejected candidates and templates outside the universe are ignored") {
    CoverageMatrix coverage(2, 3, 1 << 20);
    coverage.set(0, 0);
    coverage.set(0, 1);
    coverage.set(1, 1);
    coverage.set(1, 2);
    ThreadPool pool(1);
    const std::vector<std::uint8_t> allowed{1, 0};
    // only candidate 0 counts: templates 0 and 1 are linked, 2 is not coverable
    CHECK(openprimer::independent_bound(coverage, allowed, {}, pool).size == 1);
    const std::vector<std::uint8_t> all{1, 1};
    CHECK(openprimer::independent_bound(coverage, all, {}, pool).size == 2);
    const std::vector<std::uint64_t> universe{0b110};
    CHECK(openprimer::independent_bound(coverage, all, universe, pool).size ==
          1);
}

TEST_CASE("exact subsets match brute force and the curve is monotone") {
    const CoverageMatrix coverage = random_coverage(9, 40, 0.12, 5);
    std::vector<std::size_t> set(9);
    for (std::size_t k = 0; k < 9; ++k) {
        set[k] = k;
    }
    const auto subsets = openprimer::best_subsets(coverage, set, {},
                                                  openprimer::SubsetOptions{});
    REQUIRE(subsets.size() == 9);
    std::size_t before = 0;
    for (const auto &one : subsets) {
        CHECK(one.exact);
        CHECK(one.members.size() == one.size);
        CHECK(one.covered >= before);
        before = one.covered;
        // brute force over all subsets of this size
        std::size_t best = 0;
        for (std::uint32_t mask = 1; mask < (1U << 9); ++mask) {
            if (static_cast<std::size_t>(std::popcount(mask)) != one.size) {
                continue;
            }
            std::size_t covered = 0;
            for (std::size_t t = 0; t < 40; ++t) {
                bool hit = false;
                for (std::size_t p = 0; !hit && p < 9; ++p) {
                    hit = ((mask >> p) & 1U) != 0 && coverage.covers(p, t);
                }
                covered += hit ? 1 : 0;
            }
            best = std::max(best, covered);
        }
        CHECK(one.covered == best);
    }
}

TEST_CASE("ties in coverage go to the subset with the larger merit") {
    CoverageMatrix coverage(3, 2, 1 << 20);
    coverage.set(0, 0);
    coverage.set(1, 0);
    coverage.set(2, 1);
    const std::vector<std::size_t> set{0, 1, 2};
    const std::vector<double> merit{0.1, 0.9, 0.5};
    const auto subsets = openprimer::best_subsets(coverage, set, merit,
                                                  openprimer::SubsetOptions{});
    CHECK(subsets[1].covered == 2);
    CHECK(subsets[1].members == std::vector<std::size_t>{1, 2});
}

TEST_CASE(
    "large sets are searched heuristically and marked, never above exact") {
    const CoverageMatrix coverage = random_coverage(14, 60, 0.1, 8);
    std::vector<std::size_t> set(14);
    for (std::size_t k = 0; k < 14; ++k) {
        set[k] = k;
    }
    openprimer::SubsetOptions heuristic;
    heuristic.exact_limit = 0;
    const auto found = openprimer::best_subsets(coverage, set, {}, heuristic);
    const auto exact = openprimer::best_subsets(coverage, set, {},
                                                openprimer::SubsetOptions{});
    for (std::size_t k = 0; k < 14; ++k) {
        CHECK_FALSE(found[k].exact);
        CHECK(exact[k].exact);
        CHECK(found[k].covered <= exact[k].covered);
        CHECK(found[k].members.size() == found[k].size);
    }
    // the full set covers the same either way
    CHECK(found[13].covered == exact[13].covered);
}

TEST_CASE("uncovered templates are explained by their reason") {
    // templates: 0 covered, 1 only by an allowed candidate not selected,
    // 2 only by a rejected candidate (reason 0), 3 by candidates rejected for
    // reasons 0 and 1, 4 by none
    CoverageMatrix coverage(4, 5, 1 << 20);
    coverage.set(0, 0);
    coverage.set(1, 1);
    coverage.set(2, 2);
    coverage.set(2, 3);
    coverage.set(3, 3);
    const std::vector<std::int32_t> reason{-1, -1, 0, 1};
    const std::vector<std::uint64_t> covered{0b00001};
    const auto why =
        openprimer::explain_uncovered(coverage, reason, 2, covered);
    CHECK(why.why[0] == Why::covered);
    CHECK(why.why[1] == Why::not_selected);
    CHECK(why.why[2] == Why::rejected);
    CHECK(why.why[3] == Why::rejected);
    CHECK(why.why[4] == Why::no_candidate);
    CHECK(why.top_reason[2] == 0);
    CHECK(why.top_reason[4] == -1);
    CHECK(why.unlocked == std::vector<std::size_t>{2, 1});
}

namespace {

struct Subset {
    std::size_t covered = 0;
    double merit = 0;
    std::vector<std::size_t> members;
};

Subset measure(const CoverageMatrix &coverage, const std::vector<double> &merit,
               const std::vector<std::size_t> &members) {
    Subset out;
    out.members = members;
    for (std::size_t t = 0; t < coverage.templates(); ++t) {
        bool any = false;
        for (const std::size_t p : members) {
            any = any || coverage.covers(p, t);
        }
        out.covered += any ? 1 : 0;
    }
    for (const std::size_t p : members) {
        out.merit += merit[p];
    }
    return out;
}

bool better_subset(const Subset &a, const Subset &b) {
    return a.covered > b.covered ||
           (a.covered == b.covered && a.merit > b.merit + 1e-12);
}

// greedy selection and single swaps, written for clarity rather than speed
Subset plain_heuristic(const CoverageMatrix &coverage,
                       const std::vector<double> &merit, std::size_t size) {
    std::vector<std::size_t> chosen;
    std::vector<bool> used(coverage.primers(), false);
    for (std::size_t step = 0; step < size; ++step) {
        std::size_t pick = coverage.primers();
        std::size_t most = 0;
        for (std::size_t p = 0; p < coverage.primers(); ++p) {
            if (used[p]) {
                continue;
            }
            std::vector<std::size_t> trial = chosen;
            trial.push_back(p);
            const std::size_t covered = measure(coverage, merit, trial).covered;
            if (pick == coverage.primers() || covered > most ||
                (covered == most && merit[p] > merit[pick])) {
                pick = p;
                most = covered;
            }
        }
        used[pick] = true;
        chosen.push_back(pick);
    }
    Subset best = measure(coverage, merit, chosen);
    bool changed = true;
    while (changed) {
        changed = false;
        for (std::size_t slot = 0; slot < size; ++slot) {
            for (std::size_t p = 0; p < coverage.primers(); ++p) {
                if (used[p]) {
                    continue;
                }
                std::vector<std::size_t> trial = chosen;
                trial[slot] = p;
                const Subset now = measure(coverage, merit, trial);
                if (better_subset(now, best)) {
                    used[chosen[slot]] = false;
                    used[p] = true;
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

TEST_CASE("the subsets of large sets are those of greedy and swaps") {
    for (unsigned seed = 1; seed <= 40; ++seed) {
        const CoverageMatrix coverage =
            random_coverage(14, 90, 0.02 + (0.01 * (seed % 8)), seed);
        std::mt19937 rng(seed + 100);
        // few distinct merits, so that ties happen
        std::vector<double> merit(coverage.primers());
        for (double &m : merit) {
            m = -0.1 * static_cast<double>(rng() % 4);
        }
        std::vector<std::size_t> set(coverage.primers());
        for (std::size_t p = 0; p < set.size(); ++p) {
            set[p] = p;
        }
        openprimer::SubsetOptions options;
        options.exact_limit = 0;
        const auto found =
            openprimer::best_subsets(coverage, set, merit, options);
        REQUIRE(found.size() == set.size());
        for (std::size_t size = 1; size <= set.size(); ++size) {
            const Subset plain = plain_heuristic(coverage, merit, size);
            CHECK(found[size - 1].covered == plain.covered);
            CHECK(found[size - 1].members == plain.members);
        }
    }
}
