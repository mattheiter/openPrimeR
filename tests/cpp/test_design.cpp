// One direction of a design: coverage with the gate, selection, search, bound.

#include <algorithm>
#include <cstddef>
#include <random>
#include <set>
#include <string>
#include <vector>

#include "core/coverage.hpp"
#include "core/design.hpp"
#include "core/execution.hpp"
#include "core/sequence.hpp"
#include "doctest/doctest.h"

using openprimer::DesignOptions;
using openprimer::DesignResult;
using openprimer::Primer;
using openprimer::Template;

namespace {

struct Family {
    std::vector<std::string> sequences;
    std::vector<Primer> primers;
};

// templates that are variants of one 70-mer; the candidates are the distinct
// windows of 20 of the first positions
Family family(std::size_t count, unsigned seed) {
    std::mt19937 rng(seed);
    const std::string bases = "ACGT";
    std::string root(70, 'A');
    for (char &c : root) {
        c = bases[rng() % 4];
    }
    Family out;
    for (std::size_t i = 0; i < count; ++i) {
        std::string s = root;
        for (int k = 0; k < 4; ++k) {
            s[rng() % s.size()] = bases[rng() % 4];
        }
        out.sequences.push_back(s);
    }
    std::set<std::string> windows;
    for (const std::string &s : out.sequences) {
        for (std::size_t at = 0; at + 20 <= 30; ++at) {
            windows.insert(s.substr(at, 20));
        }
    }
    for (const std::string &w : windows) {
        out.primers.emplace_back(w, "p");
    }
    return out;
}

openprimer::TemplateSet make_set(const Family &f) {
    std::vector<Template> templates;
    templates.reserve(f.sequences.size());
    for (const std::string &s : f.sequences) {
        templates.emplace_back(s, "t", openprimer::Region{0, 40});
    }
    return openprimer::TemplateSet(std::move(templates));
}

DesignOptions options(double cutoff) {
    DesignOptions o;
    o.rules.max_mismatches = 1;
    o.rules.required_3prime = 1;
    o.gate.max_free_energy = cutoff;
    o.quality.cutoff = cutoff;
    o.quality.saturation = cutoff - 4;
    return o;
}

} // namespace

TEST_CASE("a design covers what the candidates cover and says what is left") {
    const Family f = family(40, 3);
    const auto set = make_set(f);
    openprimer::ThreadPool pool(2);
    const std::vector<double> cost(f.primers.size(), 0.0);
    const DesignResult result = openprimer::design_direction(
        f.primers, set, cost, {}, options(-11), pool);
    CHECK(result.stop == openprimer::GreedyStop::complete);
    CHECK_FALSE(result.set.empty());
    const auto covered = static_cast<std::size_t>(
        std::count(result.covered.begin(), result.covered.end(), true));
    CHECK(covered == result.coverable);
    CHECK(result.bound.size <= result.set.size());
    CHECK(result.greedy_size >= result.set.size());
    REQUIRE(result.subsets.size() == result.set.size());
    CHECK(result.subsets.back().covered == covered);
    CHECK(result.curve.back() == covered);
}

TEST_CASE("a stricter free energy cutoff covers no more") {
    const Family f = family(30, 5);
    const auto set = make_set(f);
    openprimer::ThreadPool pool(2);
    const std::vector<double> cost(f.primers.size(), 0.0);
    const DesignResult loose = openprimer::design_direction(
        f.primers, set, cost, {}, options(-9), pool);
    const DesignResult strict = openprimer::design_direction(
        f.primers, set, cost, {}, options(-40), pool);
    CHECK(strict.coverable <= loose.coverable);
    CHECK(strict.coverable == 0);
    CHECK(strict.set.empty());
}

TEST_CASE("the result does not depend on the number of threads") {
    const Family f = family(60, 9);
    const auto set = make_set(f);
    const std::vector<double> cost(f.primers.size(), 0.1);
    DesignOptions o = options(-11);
    o.beta = 0.1;
    o.local.max_iterations = 20;
    openprimer::ThreadPool one(1);
    const DesignResult a =
        openprimer::design_direction(f.primers, set, cost, {}, o, one);
    openprimer::ThreadPool four(4);
    const DesignResult b =
        openprimer::design_direction(f.primers, set, cost, {}, o, four);
    CHECK(a.set == b.set);
    CHECK(a.covered == b.covered);
}

TEST_CASE("the limit and the target are reported") {
    const Family f = family(50, 11);
    const auto set = make_set(f);
    openprimer::ThreadPool pool(2);
    const std::vector<double> cost(f.primers.size(), 0.0);
    DesignOptions o = options(-11);
    o.max_primers = 1;
    const DesignResult one =
        openprimer::design_direction(f.primers, set, cost, {}, o, pool);
    CHECK(one.set.size() == 1);
    CHECK(one.stop != openprimer::GreedyStop::interrupted);
    DesignOptions half = options(-11);
    half.required = 0.5;
    const DesignResult target =
        openprimer::design_direction(f.primers, set, cost, {}, half, pool);
    CHECK(target.curve.back() * 2 >= 50);
}

TEST_CASE("targets share one coverage and each uses only its candidates") {
    const Family f = family(40, 13);
    const auto set = make_set(f);
    openprimer::ThreadPool pool(2);
    const std::vector<double> cost(f.primers.size(), 0.0);
    std::vector<openprimer::DesignTarget> targets(3);
    targets[1].allowed.assign(f.primers.size(), 0);
    targets[2].allowed.assign(f.primers.size(), 0);
    for (std::size_t p = 0; p < f.primers.size(); ++p) {
        (p % 2 == 0 ? targets[1] : targets[2]).allowed[p] = 1;
    }
    const auto results = openprimer::design_targets(
        f.primers, set, cost, {}, options(-11), targets, pool);
    REQUIRE(results.size() == 3);
    const DesignResult single = openprimer::design_direction(
        f.primers, set, cost, {}, options(-11), pool);
    CHECK(results[0].set == single.set);
    for (std::size_t k : {1U, 2U}) {
        for (const std::size_t p : results[k].set) {
            CHECK(targets[k].allowed[p] == 1);
        }
        CHECK(results[k].coverable <= results[0].coverable);
    }
}

TEST_CASE("templates outside the universe are not needed") {
    const Family f = family(40, 17);
    const auto set = make_set(f);
    openprimer::ThreadPool pool(2);
    const std::vector<double> cost(f.primers.size(), 0.0);
    const DesignResult all = openprimer::design_direction(
        f.primers, set, cost, {}, options(-11), pool);
    DesignOptions o = options(-11);
    o.universe.assign(1, 0b1111);
    const DesignResult some =
        openprimer::design_direction(f.primers, set, cost, {}, o, pool);
    CHECK(some.set.size() <= all.set.size());
    for (std::size_t t = 0; t < 4; ++t) {
        // every template of the universe that can be covered is
        CHECK((some.covered[t] || !all.covered[t]));
    }
}

TEST_CASE("a kept coverage gives the results of a fresh one") {
    const Family f = family(80, 19);
    const auto set = make_set(f);
    openprimer::ThreadPool pool(3);
    const std::vector<double> cost(f.primers.size(), 0.1);
    DesignOptions o = options(-11);
    o.beta = 2;
    o.local.max_iterations = 20;
    openprimer::DesignCoverage kept(f.primers, set, {}, o, pool);
    // the selections of a design: windows, the final one, a repair with a
    // candidate left out, and the pair repair with a universe
    std::vector<openprimer::DesignTarget> windows(2);
    windows[0].allowed.assign(f.primers.size(), 0);
    windows[1].allowed.assign(f.primers.size(), 1);
    for (std::size_t p = 0; p < f.primers.size(); p += 2) {
        windows[0].allowed[p] = 1;
    }
    DesignOptions restricted = o;
    restricted.universe.assign(2, 0);
    restricted.universe[0] = 0xFFFF;
    std::vector<openprimer::DesignTarget> without(1, windows[1]);
    const auto first = kept.select(cost, o, windows, pool);
    without[0].allowed[first[1].set.front()] = 0;
    const struct {
        const DesignOptions &options;
        const std::vector<openprimer::DesignTarget> &targets;
    } runs[] = {{o, windows}, {o, without}, {restricted, windows}};
    for (const auto &run : runs) {
        const auto reused = kept.select(cost, run.options, run.targets, pool);
        const auto fresh = openprimer::design_targets(
            f.primers, set, cost, {}, run.options, run.targets, pool);
        REQUIRE(reused.size() == fresh.size());
        for (std::size_t k = 0; k < fresh.size(); ++k) {
            CHECK(reused[k].set == fresh[k].set);
            CHECK(reused[k].covered == fresh[k].covered);
            CHECK(reused[k].curve == fresh[k].curve);
            CHECK(reused[k].cost == fresh[k].cost);
        }
    }
    CHECK(kept.quality_rows() > 0);
    CHECK(kept.quality_rows() <= kept.candidates());
}

TEST_CASE("qualities computed on demand give the results of whole rows") {
    const Family f = family(80, 23);
    const auto set = make_set(f);
    openprimer::ThreadPool pool(3);
    const std::vector<double> cost(f.primers.size(), 0.1);
    DesignOptions o = options(-11);
    o.beta = 2;
    o.local.max_iterations = 20;
    std::vector<openprimer::DesignTarget> targets(1);
    targets[0].allowed.assign(f.primers.size(), 1);
    // a candidate with only some of its values prepared, in two parts
    openprimer::DesignCoverage partial(f.primers, set, {}, o, pool);
    for (std::size_t p = 0; p < f.primers.size(); p += 3) {
        const std::vector<std::uint32_t> some{1, 5, 9, 33, 70};
        partial.prepare_qualities(p, some, pool);
        const std::vector<std::uint32_t> more{5, 6, 7, 70, 71};
        partial.prepare_qualities(p, more, pool);
    }
    const auto from_partial = partial.select(cost, o, targets, pool);
    const auto fresh =
        openprimer::design_targets(f.primers, set, cost, {}, o, targets, pool);
    REQUIRE(from_partial.size() == fresh.size());
    CHECK(from_partial[0].set == fresh[0].set);
    CHECK(from_partial[0].covered == fresh[0].covered);
    CHECK(from_partial[0].cost == fresh[0].cost);
    CHECK(from_partial[0].local.quality == fresh[0].local.quality);
    // the same for another number of threads
    openprimer::ThreadPool one(1);
    const auto single =
        openprimer::design_targets(f.primers, set, cost, {}, o, targets, one);
    CHECK(single[0].set == fresh[0].set);
    CHECK(single[0].local.quality == fresh[0].local.quality);
}

TEST_CASE("a budget for the quality rows does not change the results") {
    const Family f = family(80, 23);
    const auto set = make_set(f);
    openprimer::ThreadPool pool(3);
    const std::vector<double> cost(f.primers.size(), 0.1);
    DesignOptions o = options(-11);
    o.beta = 2;
    o.local.max_iterations = 20;
    std::vector<openprimer::DesignTarget> targets(1);
    targets[0].allowed.assign(f.primers.size(), 1);
    openprimer::DesignCoverage free_rows(f.primers, set, {}, o, pool);
    const auto reference = free_rows.select(cost, o, targets, pool);
    // room for a few rows only: the others are dropped and computed again
    DesignOptions tight = o;
    tight.max_quality_bytes = 2000;
    openprimer::DesignCoverage bounded(f.primers, set, {}, tight, pool);
    const auto limited = bounded.select(cost, tight, targets, pool);
    REQUIRE(limited.size() == reference.size());
    CHECK(limited[0].set == reference[0].set);
    CHECK(limited[0].covered == reference[0].covered);
    CHECK(limited[0].cost == reference[0].cost);
    CHECK(limited[0].local.quality == reference[0].local.quality);
    CHECK(free_rows.quality_bytes() > bounded.quality_bytes());
    // one row is always there, whatever its size
    CHECK(bounded.quality_bytes() <
          tight.max_quality_bytes + (free_rows.quality_bytes() / 2));
}

TEST_CASE("the extra filter knows which candidate a quality is for") {
    const std::string site = "GCATGCGTCAGGATCCGTAGCATG";
    std::string mismatched = site;
    mismatched[4] = 'A';
    const std::vector<Primer> primers = {
        Primer("TTTTTTTTTTTTTTTTTTTTTTTT", "none"),
        Primer(mismatched, "mismatched"), Primer(site, "perfect")};
    Family f;
    f.sequences.assign(3, "AAAA" + site + "AAAAAAAAAAAA");
    const auto set = make_set(f);
    openprimer::ThreadPool pool(2);
    const std::vector<double> cost(primers.size(), 0.0);
    DesignOptions o = options(-11);
    o.beta = 2;
    // no site of the first candidate counts
    const openprimer::SiteFilter filter = [](unsigned,
                                             const openprimer::Match &match) {
        return match.primer != 0;
    };
    const DesignResult result =
        openprimer::design_direction(primers, set, cost, filter, o, pool);
    REQUIRE(result.set.size() == 1);
    CHECK(result.set.front() == 2);
}

TEST_CASE("only the best target is summarized when the others are discarded") {
    const Family f = family(40, 23);
    const auto set = make_set(f);
    openprimer::ThreadPool pool(2);
    const std::vector<double> cost(f.primers.size(), 0.0);
    std::vector<openprimer::DesignTarget> targets(2);
    targets[0].allowed.assign(f.primers.size(), 0);
    targets[0].allowed[0] = 1;
    DesignOptions o = options(-11);
    const auto full =
        openprimer::design_targets(f.primers, set, cost, {}, o, targets, pool);
    o.search_best_only = true;
    const auto few =
        openprimer::design_targets(f.primers, set, cost, {}, o, targets, pool);
    for (std::size_t k = 0; k < 2; ++k) {
        CHECK(few[k].set == full[k].set);
        CHECK(few[k].covered == full[k].covered);
        CHECK(few[k].cost == full[k].cost);
    }
    // the second target may use every candidate and is the best
    CHECK(few[0].subsets.empty());
    CHECK(few[1].subsets.size() == full[1].subsets.size());
    CHECK(few[1].bound.size == full[1].bound.size);
}

TEST_CASE("replacements keep what only the replaced primer covers") {
    const Family f = family(120, 29);
    const auto set = make_set(f);
    openprimer::ThreadPool pool(2);
    const DesignOptions o = options(-9);
    openprimer::DesignCoverage coverage(f.primers, set, {}, o, pool);
    std::vector<double> cost(f.primers.size());
    for (std::size_t p = 0; p < cost.size(); ++p) {
        cost[p] = static_cast<double>(p % 3);
    }
    const std::vector<openprimer::DesignTarget> all(1);
    const DesignResult design = coverage.select(cost, o, all, pool).front();
    REQUIRE(design.set.size() > 1);
    const auto covered_by = [&](const std::vector<std::size_t> &members) {
        return coverage.assess(members, cost, o.subsets, {}, pool).covered;
    };
    std::size_t tried = 0;
    for (std::size_t k = 0; k < design.set.size(); ++k) {
        const auto found = coverage.replacements(design.set, k, cost, {},
                                                 f.primers.size(), pool);
        CHECK(found.needed);
        for (std::size_t i = 0; i < found.candidates.size(); ++i) {
            const std::size_t p = found.candidates[i];
            CHECK(std::count(design.set.begin(), design.set.end(), p) == 0);
            if (i > 0) {
                CHECK(cost[found.candidates[i - 1]] <= cost[p]);
            }
            std::vector<std::size_t> swapped = design.set;
            swapped[k] = p;
            const auto after = covered_by(swapped);
            for (std::size_t t = 0; t < after.size(); ++t) {
                CHECK((after[t] || !design.covered[t]));
            }
            ++tried;
        }
        const auto sums =
            coverage.replacement_quality(design.set, k, found.candidates, pool);
        REQUIRE(sums.size() == found.candidates.size());
        for (const double sum : sums) {
            CHECK(sum > 0);
        }
        CHECK(coverage.replacements(design.set, k, cost, {}, 1, pool)
                  .candidates.size() <= 1);
    }
    CHECK(tried > 0);
    // a second copy of a primer covers nothing alone
    std::vector<std::size_t> twice = design.set;
    twice.push_back(design.set.front());
    const auto none = coverage.replacements(twice, 0, cost, {}, 10, pool);
    CHECK_FALSE(none.needed);
    CHECK(none.candidates.empty());
    // an unchanged set is assessed as it was selected
    const DesignResult again =
        coverage.assess(design.set, cost, o.subsets, {}, pool);
    CHECK(again.covered == design.covered);
    CHECK(again.cost == design.cost);
    CHECK(again.subsets.size() == design.subsets.size());
}

TEST_CASE("a gate on demand selects what a gate of every pair selects") {
    // strict cutoffs, so that the gate removes many pairs
    std::size_t saved = 0;
    for (const unsigned seed : {31U, 37U, 41U}) {
        const Family f = family(90, seed);
        const auto set = make_set(f);
        std::vector<double> cost(f.primers.size());
        for (std::size_t p = 0; p < cost.size(); ++p) {
            cost[p] = 0.01 * static_cast<double>(p % 7);
        }
        std::vector<openprimer::DesignTarget> targets(2);
        targets[1].allowed.assign(f.primers.size(), 0);
        for (std::size_t p = 0; p < f.primers.size(); p += 3) {
            targets[1].allowed[p] = 1;
        }
        for (const double cutoff : {-11.0, -14.0, -16.0}) {
            for (const double beta : {0.0, 2.0}) {
                for (const std::size_t limit :
                     {std::size_t{0}, std::size_t{2}}) {
                    for (const double required : {1.0, 0.7}) {
                        DesignOptions o = options(cutoff);
                        o.beta = beta;
                        o.max_primers = limit;
                        o.required = required;
                        o.local.max_iterations = 10;
                        openprimer::ThreadPool one(1);
                        openprimer::ThreadPool four(4);
                        openprimer::DesignCoverage eager(f.primers, set, {}, o,
                                                         four);
                        eager.decide_all(four);
                        const auto all = eager.select(cost, o, targets, four);
                        openprimer::DesignCoverage lazy(f.primers, set, {}, o,
                                                        one);
                        const auto some = lazy.select(cost, o, targets, one);
                        REQUIRE(some.size() == all.size());
                        for (std::size_t k = 0; k < all.size(); ++k) {
                            CHECK(some[k].set == all[k].set);
                            CHECK(some[k].curve == all[k].curve);
                            CHECK(some[k].covered == all[k].covered);
                            CHECK(some[k].coverable == all[k].coverable);
                            CHECK(some[k].stop == all[k].stop);
                            CHECK(some[k].cost == all[k].cost);
                            CHECK(some[k].local.quality ==
                                  all[k].local.quality);
                        }
                        saved +=
                            all.back().gate_computed > some.back().gate_computed
                                ? all.back().gate_computed -
                                      some.back().gate_computed
                                : 0;
                        const auto &members = some.front().set;
                        for (std::size_t m = 0; m < members.size(); ++m) {
                            const auto a = eager.replacements(
                                members, m, cost, {}, f.primers.size(), four);
                            const auto b = lazy.replacements(
                                members, m, cost, {}, f.primers.size(), one);
                            CHECK(a.needed == b.needed);
                            CHECK(a.candidates == b.candidates);
                        }
                    }
                }
            }
        }
    }
    CHECK(saved > 0);
}
