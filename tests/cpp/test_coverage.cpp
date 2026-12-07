// Coverage rows and site tables against the same reductions of the reference
// matcher's results, their memory limits and the choice of the best site.

#include <bit>
#include <cstddef>
#include <cstdint>
#include <map>
#include <random>
#include <set>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "core/coverage.hpp"
#include "doctest/doctest.h"
#include "reference_matcher.hpp"

using openprimer::CoverageMatrix;
using openprimer::Match;
using openprimer::PlacedSite;
using openprimer::Primer;
using openprimer::RegionRule;
using openprimer::ResultTooLarge;
using openprimer::SearchMethod;
using openprimer::SearchRules;
using openprimer::SiteFilter;
using openprimer::Sites;
using openprimer::Template;
using openprimer::TemplateSet;
using openprimer::ThreadPool;
using openprimer::testing::reference_matches;
using openprimer::testing::ReferenceTemplate;

namespace {

struct Case {
    std::vector<std::string> texts;
    std::vector<ReferenceTemplate> references;
    std::vector<Primer> primers;
    std::vector<Template> templates;
    SearchRules rules;
};

// more templates than one word of a coverage row, similar to each other, so
// that primers cover many of them and often at several sites
Case similar_templates() {
    // a fixed seed, so that a failure can be repeated
    std::mt19937_64 random(3); // NOLINT(bugprone-random-generator-seed)
    const auto base = [&] { return "ACGT"[random() % 4]; };
    std::string common(60, 'A');
    for (char &symbol : common) {
        symbol = base();
    }
    common += common.substr(0, 30); // a repeat
    Case result;
    result.references.reserve(150);
    result.templates.reserve(150);
    for (int t = 0; t < 150; ++t) {
        std::string sequence = common;
        for (int change = 0; change < 6; ++change) {
            sequence[random() % sequence.size()] = base();
        }
        result.references.push_back({sequence, {0, sequence.size()}});
        result.templates.emplace_back(sequence, "template",
                                      openprimer::Region{0, sequence.size()});
    }
    result.texts.reserve(140);
    result.primers.reserve(140);
    for (std::size_t p = 0; p < 140; ++p) {
        result.texts.push_back(
            common.substr(random() % (common.size() - 18), 18));
        result.primers.emplace_back(result.texts.back(), "primer");
    }
    result.rules.max_mismatches = 3;
    return result;
}

// the fewest mismatches, then the first start
std::vector<Match> best_of(const std::vector<Match> &matches,
                           const SiteFilter &filter) {
    std::map<std::pair<std::uint32_t, std::uint32_t>, Match> best;
    for (const Match &match : matches) {
        if (filter && !filter(0, match)) {
            continue;
        }
        const auto [at, added] =
            best.emplace(std::pair(match.primer, match.template_index), match);
        if (!added && std::popcount(match.mismatches) <
                          std::popcount(at->second.mismatches)) {
            at->second = match;
        }
    }
    std::vector<Match> result;
    result.reserve(best.size());
    for (const auto &entry : best) {
        result.push_back(entry.second);
    }
    return result;
}

constexpr std::size_t unlimited = SIZE_MAX;

} // namespace

TEST_CASE(
    "coverage and sites follow from the matches, with and without filter") {
    const Case data = similar_templates();
    const TemplateSet set(data.templates);
    const auto matches =
        reference_matches(data.texts, data.references, data.rules);
    // a filter that often rules out the site with the fewest mismatches
    const SiteFilter picky = [](unsigned, const Match &match) {
        return match.mismatches != 0 && match.start % 3 != 0;
    };
    for (const SiteFilter &filter : {SiteFilter{}, picky}) {
        const auto best = best_of(matches, filter);
        REQUIRE(best.size() > 1000);
        std::vector<Match> passing;
        for (const Match &match : matches) {
            if (!filter || filter(0, match)) {
                passing.push_back(match);
            }
        }
        REQUIRE(passing.size() > best.size());
        std::set<std::pair<std::size_t, std::size_t>> pairs;
        for (const Match &match : best) {
            pairs.emplace(match.primer, match.template_index);
        }
        for (const SearchMethod method :
             {SearchMethod::scan, SearchMethod::index}) {
            for (const unsigned threads : {1U, 4U}) {
                CAPTURE(static_cast<int>(method));
                CAPTURE(threads);
                ThreadPool pool(threads);
                CHECK(openprimer::find_sites(data.primers, set, data.rules,
                                             pool, Sites::best, unlimited,
                                             filter, {}, method) == best);
                CHECK(openprimer::find_sites(data.primers, set, data.rules,
                                             pool, Sites::all, unlimited,
                                             filter, {}, method) == passing);
                const CoverageMatrix covered = openprimer::find_coverage(
                    data.primers, set, data.rules, pool, unlimited, filter, {},
                    method);
                std::size_t total = 0;
                bool right = true;
                for (std::size_t p = 0; p < covered.primers(); ++p) {
                    total += covered.count(p);
                    for (std::size_t t = 0; t < covered.templates(); ++t) {
                        right = right &&
                                covered.covers(p, t) == pairs.contains({p, t});
                    }
                }
                CHECK(right);
                CHECK(total == pairs.size());
            }
        }
    }
}

TEST_CASE("the best sites in and outside the allowed region are told apart") {
    Case data = similar_templates();
    // allowed regions that differ between templates
    std::vector<Template> templates;
    templates.reserve(data.references.size());
    for (std::size_t t = 0; t < data.references.size(); ++t) {
        ReferenceTemplate &target = data.references[t];
        target.allowed = {t % 40, 40 + (t % 50)};
        templates.emplace_back(target.sequence, "template", target.allowed);
    }
    const TemplateSet set(std::move(templates));
    for (const RegionRule definition :
         {RegionRule::within, RegionRule::overlap}) {
        SearchRules rules = data.rules;
        rules.region = definition;
        const auto inside =
            reference_matches(data.texts, data.references, rules);
        rules.region = RegionRule::ignore;
        std::vector<Match> outside;
        std::size_t next = 0;
        for (const Match &match :
             reference_matches(data.texts, data.references, rules)) {
            if (next < inside.size() && inside[next] == match) {
                ++next;
            } else {
                outside.push_back(match);
            }
        }
        REQUIRE(next == inside.size());
        std::map<std::tuple<std::uint32_t, std::uint32_t, bool>, Match> wanted;
        for (const Match &match : best_of(inside, {})) {
            wanted.emplace(
                std::tuple(match.primer, match.template_index, false), match);
        }
        for (const Match &match : best_of(outside, {})) {
            wanted.emplace(std::tuple(match.primer, match.template_index, true),
                           match);
        }
        std::vector<PlacedSite> expected;
        expected.reserve(wanted.size());
        for (const auto &[key, match] : wanted) {
            expected.push_back({match, !std::get<2>(key)});
        }
        REQUIRE(inside.size() > 100);
        REQUIRE(outside.size() > 100);
        for (const unsigned threads : {1U, 4U}) {
            ThreadPool pool(threads);
            CHECK(openprimer::find_best_by_region(data.primers, set, data.rules,
                                                  definition, pool,
                                                  unlimited) == expected);
        }
    }
}

TEST_CASE("a worker keeps the 64 templates of a coverage word to itself") {
    const Case data = similar_templates();
    const TemplateSet set(data.templates);
    for (const SearchMethod method :
         {SearchMethod::scan, SearchMethod::index}) {
        ThreadPool pool(4);
        std::vector<std::map<std::pair<std::size_t, std::size_t>, int>> seen(
            pool.size());
        openprimer::search(
            data.primers, set, data.rules, pool,
            [&](unsigned worker, std::span<const Match> matches) {
                const Match &first = matches.front();
                ++seen[worker][{first.primer, first.template_index / 64}];
            },
            {}, method);
        std::set<std::pair<std::size_t, std::size_t>> owned;
        std::size_t claims = 0;
        for (const auto &words : seen) {
            claims += words.size();
            for (const auto &word : words) {
                owned.insert(word.first);
            }
        }
        CHECK(claims == owned.size());
    }
}

TEST_CASE("results that do not fit their memory are refused") {
    CHECK_NOTHROW(CoverageMatrix(10, 129, std::size_t{10} * 3 * 8));
    CHECK_THROWS_AS(CoverageMatrix(10, 129, (std::size_t{10} * 3 * 8) - 1),
                    ResultTooLarge);
    CHECK_THROWS_AS(CoverageMatrix(SIZE_MAX / 2, 1000, SIZE_MAX),
                    ResultTooLarge);
    CHECK_NOTHROW(CoverageMatrix(10, 0, 0));

    const std::vector<Primer> primers{{"AA", "primer"}};
    const TemplateSet set({Template(std::string(100, 'A'), "a", {0, 100})});
    for (const unsigned threads : {1U, 3U}) {
        ThreadPool pool(threads);
        CHECK(openprimer::find_sites(primers, set, {}, pool, Sites::all, 99)
                  .size() == 99);
        CHECK_THROWS_WITH_AS(
            openprimer::find_sites(primers, set, {}, pool, Sites::all, 98),
            "there are 99 binding sites, more than the 98 that were allowed",
            ResultTooLarge);
        CHECK(openprimer::find_sites(primers, set, {}, pool, Sites::best, 1) ==
              std::vector<Match>{{0, 0, 0, 0}});
    }
}

TEST_CASE("the filter is asked only about sites that could be the best") {
    const std::vector<Match> matches{
        {0, 0, 1, 0b11}, {0, 0, 2, 0b1}, {0, 0, 3, 0b10}, {0, 0, 4, 0b0}};
    std::vector<std::uint32_t> asked;
    const SiteFilter record = [&](unsigned, const Match &match) {
        asked.push_back(match.start);
        return match.start != 4;
    };
    const Match *best = openprimer::best_site(0, matches, record);
    REQUIRE(best != nullptr);
    CHECK(best->start == 2);
    CHECK(asked == std::vector<std::uint32_t>{1, 2, 4});
}

TEST_CASE("required templates are checked across the words of a row") {
    std::vector<std::uint64_t> wanted(3, 0);
    wanted[2] = 0b101;
    const openprimer::RequiredTemplates required(wanted);
    CHECK_FALSE(required.empty());
    CHECK(required.covered_by(std::vector<std::uint64_t>{0, 0, 0b111}));
    CHECK_FALSE(required.covered_by(std::vector<std::uint64_t>{~0ULL, 7, 4}));
    const openprimer::RequiredTemplates none(std::vector<std::uint64_t>(3, 0));
    CHECK(none.empty());
    CHECK(none.covered_by(std::vector<std::uint64_t>(3, 0)));
}
