// The scan against the reference matcher, on random sequences built to match
// and on the bundled HIV templates, which are rich in IUPAC codes.

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <random>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "core/coverage.hpp"
#include "core/scan.hpp"
#include "core/search.hpp"
#include "core/seed_index.hpp"
#include "doctest/doctest.h"
#include "reference_matcher.hpp"

using openprimer::Match;
using openprimer::Primer;
using openprimer::Region;
using openprimer::RegionRule;
using openprimer::SearchMethod;
using openprimer::SearchRules;
using openprimer::Template;
using openprimer::TemplateSet;
using openprimer::ThreadPool;
using openprimer::testing::reference_matches;
using openprimer::testing::ReferenceTemplate;

namespace {

using Random = std::mt19937_64;

std::size_t below(Random &random, std::size_t limit) {
    return random() % limit;
}

// mostly A, C, G and T; `ambiguous` in a thousand are other codes
std::string sequence(Random &random, std::size_t length,
                     std::size_t ambiguous) {
    const std::string others = "RYSWKMBDHVNNNN";
    std::string result(length, 'A');
    for (char &symbol : result) {
        symbol = below(random, 1000) < ambiguous
                     ? others[below(random, others.size())]
                     : "ACGT"[below(random, 4)];
    }
    return result;
}

// a stretch of a template with some positions replaced, or an unrelated one
std::string primer(Random &random,
                   const std::vector<ReferenceTemplate> &templates,
                   std::size_t max_length) {
    const std::size_t length = 1 + below(random, max_length);
    const std::string &source =
        templates[below(random, templates.size())].sequence;
    if (source.size() < length || below(random, 8) == 0) {
        return sequence(random, length, 100);
    }
    std::string result =
        source.substr(below(random, source.size() - length + 1), length);
    const std::size_t changes = below(random, 10);
    for (std::size_t n = 0; n < changes; ++n) {
        result[below(random, length)] = sequence(random, 1, 150).front();
    }
    return result;
}

// all matches of a search
std::vector<Match> all_matches(const std::vector<Primer> &primers,
                               const TemplateSet &set, const SearchRules &rules,
                               ThreadPool &pool, SearchMethod method,
                               const openprimer::Control &control = {}) {
    return openprimer::find_sites(primers, set, rules, pool,
                                  openprimer::Sites::all, SIZE_MAX, {}, control,
                                  method);
}

std::vector<Match> found_by(SearchMethod method,
                            const std::vector<std::string> &primers,
                            const std::vector<ReferenceTemplate> &templates,
                            const SearchRules &rules, unsigned threads) {
    std::vector<Primer> encoded;
    encoded.reserve(primers.size());
    for (const std::string &text : primers) {
        encoded.emplace_back(text, "primer");
    }
    std::vector<Template> targets;
    targets.reserve(templates.size());
    for (const ReferenceTemplate &target : templates) {
        targets.emplace_back(target.sequence, "template", target.allowed);
    }
    const TemplateSet set(std::move(targets));
    ThreadPool pool(threads);
    return all_matches(encoded, set, rules, pool, method);
}

TEST_CASE("the index refuses a plan it was not built for") {
    openprimer::SearchRules rules;
    rules.max_mismatches = 1;
    std::vector<Template> targets;
    targets.emplace_back("ACGTACGTACGTACGTACGTAAACCCGGGTTT", "template",
                         openprimer::Region{0, 32});
    const TemplateSet set(std::move(targets));
    const Primer primer("ACGTACGTACGTACGTACGT", "primer");
    ThreadPool pool(1);
    const openprimer::SeedPlan unusable{};
    const openprimer::SeedIndex index(set, std::span(&unusable, 1), 20, rules,
                                      pool);
    std::vector<Match> matches;
    CHECK_THROWS_AS(index.find(primer, unusable, 0, matches),
                    std::invalid_argument);
}

// Compares the index asked for two exact blocks with the reference, over the
// primers that can be looked up that way; returns how many matches there were.
std::size_t check_paired(const std::vector<std::string> &primers,
                         const std::vector<ReferenceTemplate> &templates,
                         const SearchRules &rules,
                         const std::vector<Match> &expected) {
    std::vector<Primer> encoded;
    std::vector<openprimer::SeedPlan> plans;
    std::size_t max_length = 0;
    for (const std::string &text : primers) {
        encoded.emplace_back(text, "primer");
        plans.push_back(openprimer::plan_seeds(encoded.back(), rules, 2));
        max_length = std::max(max_length, text.size());
    }
    std::vector<Template> targets;
    targets.reserve(templates.size());
    for (const ReferenceTemplate &target : templates) {
        targets.emplace_back(target.sequence, "template", target.allowed);
    }
    const TemplateSet set(std::move(targets));
    ThreadPool pool(2);
    const openprimer::SeedIndex index(set, plans, max_length, rules, pool);
    std::vector<Match> found;
    std::vector<Match> wanted;
    for (std::uint32_t p = 0; p < primers.size(); ++p) {
        if (!plans[p].usable()) {
            continue;
        }
        std::vector<Match> matches;
        index.find(encoded[p], plans[p], p, matches);
        found.insert(found.end(), matches.begin(), matches.end());
        std::copy_if(expected.begin(), expected.end(),
                     std::back_inserter(wanted),
                     [&](const Match &match) { return match.primer == p; });
    }
    CHECK(found == wanted);
    return found.size();
}

constexpr SearchMethod methods[] = {SearchMethod::scan, SearchMethod::index,
                                    SearchMethod::automatic};

SearchRules random_rules(Random &random) {
    SearchRules rules;
    // few mismatches more often: there the index applies
    const std::size_t limits[] = {0, 1, 1, 2,  2,  3,  3,  3,   4,
                                  5, 7, 8, 12, 16, 31, 64, 1000};
    rules.max_mismatches = limits[below(random, std::size(limits))];
    if (below(random, 2) == 0) {
        rules.required_3prime = random() & random() & random();
    }
    rules.max_template_n = below(random, 4);
    rules.region = static_cast<RegionRule>(below(random, 3));
    return rules;
}

// the bundled sequences without their gaps
std::vector<std::string> fasta(const std::string &path) {
    std::ifstream input(std::string(OPENPRIMER_SOURCE_DIR) + "/" + path);
    std::vector<std::string> result;
    std::string line;
    while (std::getline(input, line)) {
        if (!line.empty() && line.front() == '>') {
            result.emplace_back();
            continue;
        }
        for (const char symbol : line) {
            if (openprimer::base_mask(symbol) != 0 && !result.empty()) {
                result.back() += symbol;
            }
        }
    }
    return result;
}

} // namespace

TEST_CASE("both searches agree with the reference on random sequences") {
    // a fixed seed, so that a failure can be repeated
    Random random(23); // NOLINT(bugprone-random-generator-seed)
    std::size_t found = 0;
    std::size_t paired = 0;
    for (int round = 0; round < 400; ++round) {
        std::vector<ReferenceTemplate> templates;
        const std::size_t count = 1 + below(random, 5);
        for (std::size_t t = 0; t < count; ++t) {
            // lengths around the word boundaries of the planes too
            const std::size_t length =
                below(random, 4) == 0
                    ? 64 * (1 + below(random, 3)) + below(random, 3) - 1
                    : below(random, 300);
            const std::size_t first = below(random, length + 1);
            const std::size_t last = first + below(random, length - first + 1);
            templates.push_back(
                {sequence(random, length, below(random, 200)), {first, last}});
            // now and then the allowed region of the one before, elsewhere in
            // a sequence of its own: the index searches such a region once
            if (t > 0 && below(random, 3) == 0) {
                const ReferenceTemplate &before = templates[t - 1];
                const std::string shared = before.sequence.substr(
                    before.allowed.begin,
                    before.allowed.end - before.allowed.begin);
                std::string moved = sequence(random, below(random, 90), 50);
                const Region region{moved.size(), moved.size() + shared.size()};
                moved += shared;
                moved += sequence(random, below(random, 90), 50);
                templates.back() = {moved, region};
            }
        }
        std::vector<std::string> primers;
        primers.reserve(12);
        for (int p = 0; p < 12; ++p) {
            primers.push_back(
                primer(random, templates, round % 3 == 0 ? 64 : 24));
        }
        const SearchRules rules = random_rules(random);
        const auto expected = reference_matches(primers, templates, rules);
        found += expected.size();
        CAPTURE(round);
        for (const SearchMethod method : methods) {
            CAPTURE(static_cast<int>(method));
            CHECK(found_by(method, primers, templates, rules, 2) == expected);
        }
        // building the many tables takes long under the sanitizers
        if (round % 4 == 0) {
            paired += check_paired(primers, templates, rules, expected);
        }
    }
    CHECK(found > 20000);
    CHECK(paired > 500);
}

TEST_CASE("templates with the same allowed region are found out") {
    std::vector<Template> targets;
    targets.emplace_back("ACGTACGTAAAA", "first", Region{0, 8});
    targets.emplace_back("GGACGTACGTCC", "moved", Region{2, 10});
    targets.emplace_back("ACGTACGAAAAA", "other", Region{0, 8});
    targets.emplace_back("ACGTACGT", "same", Region{0, 8});
    const TemplateSet set(std::move(targets));
    SearchRules rules;
    const openprimer::Repeats repeats = openprimer::find_repeats(set, rules);
    REQUIRE(repeats.any());
    CHECK(repeats.copies[0] == std::vector<std::uint32_t>{1, 3});
    CHECK(repeats.repeated == std::vector<std::uint8_t>{0, 1, 0, 1});
    // the sites of the others depend on more than their allowed regions
    rules.region = RegionRule::ignore;
    CHECK(!openprimer::find_repeats(set, rules).any());
}

TEST_CASE("every mismatch limit counts exactly") {
    // a primer against copies of itself with 0, 1, 2, ... changed positions
    const std::string original(64, 'A');
    std::vector<ReferenceTemplate> templates;
    for (std::size_t changed = 0; changed <= 64; ++changed) {
        std::string copy = original;
        std::fill_n(copy.begin(), changed, 'C');
        templates.push_back({copy, {0, 64}});
    }
    for (std::size_t limit = 0; limit <= 65; ++limit) {
        SearchRules rules;
        rules.max_mismatches = limit;
        const auto found =
            found_by(SearchMethod::scan, {original}, templates, rules, 1);
        CHECK(found_by(SearchMethod::index, {original}, templates, rules, 1) ==
              found);
        CAPTURE(limit);
        REQUIRE(found.size() == std::min<std::size_t>(limit + 1, 65));
        CHECK(found.back().template_index == found.size() - 1);
    }
}

TEST_CASE("every scan kernel finds the matches of the reference") {
    using openprimer::ScanKernel;
    Random random(17); // NOLINT(bugprone-random-generator-seed)
    // lengths around and far beyond the blocks of the widest kernel
    std::vector<ReferenceTemplate> templates;
    for (const std::size_t length : {1U, 63U, 255U, 256U, 257U, 300U, 511U,
                                     512U, 513U, 700U, 1500U, 5000U}) {
        templates.push_back({sequence(random, length, 30),
                             Region{below(random, (length / 2) + 1),
                                    length - below(random, (length / 3) + 1)}});
    }
    std::vector<std::string> texts;
    std::vector<Primer> primers;
    std::vector<std::uint32_t> selected;
    for (std::uint32_t p = 0; p < 60; ++p) {
        texts.push_back(primer(random, templates, 64));
        primers.emplace_back(texts.back(), "primer");
        selected.push_back(p);
    }
    std::vector<Template> targets;
    targets.reserve(templates.size());
    for (const ReferenceTemplate &target : templates) {
        targets.emplace_back(target.sequence, "template", target.allowed);
    }
    const TemplateSet set(std::move(targets));
    ThreadPool pool(3);
    REQUIRE(openprimer::scan_kernel_available(openprimer::best_scan_kernel()));
    for (int round = 0; round < 40; ++round) {
        const SearchRules rules = random_rules(random);
        const std::vector<Match> expected =
            reference_matches(texts, templates, rules);
        for (const ScanKernel kernel :
             {ScanKernel::automatic, ScanKernel::words, ScanKernel::pairs,
              ScanKernel::quads}) {
            if (!openprimer::scan_kernel_available(kernel)) {
                continue;
            }
            std::vector<std::vector<Match>> parts(pool.size());
            openprimer::scan_selected(
                primers, selected, set, rules, pool,
                [&](unsigned worker, std::span<const Match> matches) {
                    parts[worker].insert(parts[worker].end(), matches.begin(),
                                         matches.end());
                },
                {}, kernel);
            std::vector<Match> found;
            for (const auto &part : parts) {
                found.insert(found.end(), part.begin(), part.end());
            }
            const auto place = [](const Match &m) {
                return std::tuple(m.primer, m.template_index, m.start);
            };
            std::sort(found.begin(), found.end(),
                      [&](const Match &a, const Match &b) {
                          return place(a) < place(b);
                      });
            CAPTURE(round);
            CAPTURE(static_cast<int>(kernel));
            REQUIRE(found == expected);
        }
    }
}

TEST_CASE("the matches do not depend on the number of threads") {
    Random random(5); // NOLINT(bugprone-random-generator-seed)
    std::vector<ReferenceTemplate> templates;
    templates.reserve(100);
    for (int t = 0; t < 100; ++t) {
        templates.push_back({sequence(random, 200, 20), {0, 200}});
    }
    std::vector<std::string> primers;
    primers.reserve(200);
    for (int p = 0; p < 200; ++p) {
        primers.push_back(primer(random, templates, 22));
    }
    SearchRules rules;
    rules.max_mismatches = 3;
    const auto expected =
        found_by(SearchMethod::scan, primers, templates, rules, 1);
    CHECK(!expected.empty());
    for (const SearchMethod method : methods) {
        for (const unsigned threads : {1U, 2U, 3U, 8U}) {
            CAPTURE(static_cast<int>(method));
            CAPTURE(threads);
            CHECK(found_by(method, primers, templates, rules, threads) ==
                  expected);
        }
    }
}

// Everything that makes the index visit a site more than once: repeats, so that
// all blocks match; codes on both sides, so that several keys of a block fit;
// and stretches with too many readings to be listed under keys.
TEST_CASE("the index reports each site once") {
    const std::vector<ReferenceTemplate> templates{
        {std::string(80, 'A'), {0, 80}},
        {"ACGTRRRRRRRRACGTACGTNNNNNNNNNNACGTACGTYYYYACGT", {0, 46}},
        {"RRRRRRRRRRRRRRRRRRRRRRRR", {0, 24}},
        {"NNNNNNNNNNNNNNNNNNNNNNNN", {0, 24}}};
    const std::vector<std::string> primers{
        "AAAAAAAAAAAA", "ARRARRARRARR", "RRRRRRRRRRRR",
        "ACGTRRGAACGT", "NNACGTACGTNN", "ACGTACGTACGTACGTACGT"};
    for (const std::size_t limit : {0U, 1U, 2U, 3U}) {
        for (const std::size_t max_n : {0U, 2U, 20U}) {
            SearchRules rules;
            rules.max_mismatches = limit;
            rules.max_template_n = max_n;
            const auto expected = reference_matches(primers, templates, rules);
            CAPTURE(limit);
            CAPTURE(max_n);
            CHECK(!expected.empty());
            CHECK(found_by(SearchMethod::index, primers, templates, rules, 2) ==
                  expected);
            CHECK(check_paired(primers, templates, rules, expected) > 0);
        }
    }
}

TEST_CASE("pairs of blocks are used where they save more than they cost") {
    // a fixed seed, so that a failure can be repeated
    Random random(59); // NOLINT(bugprone-random-generator-seed)
    std::vector<Template> targets;
    targets.reserve(100);
    for (int t = 0; t < 100; ++t) {
        targets.emplace_back(sequence(random, 200, 0), "template",
                             Region{0, 200});
    }
    const TemplateSet set(std::move(targets));
    SearchRules rules;
    rules.max_mismatches = 3;
    ThreadPool pool(2);
    for (const std::size_t count : {100U, 50000U}) {
        std::vector<Primer> primers;
        std::vector<openprimer::SeedPlan> plans;
        std::vector<std::uint32_t> all;
        for (std::size_t p = 0; p < count; ++p) {
            all.push_back(static_cast<std::uint32_t>(p));
            primers.emplace_back(sequence(random, 18, 0), "primer");
            plans.push_back(openprimer::plan_seeds(primers.back(), rules));
        }
        openprimer::pair_blocks(primers, all, set, {}, 18, rules, plans, pool);
        const auto pairs = std::count_if(plans.begin(), plans.end(),
                                         [](const openprimer::SeedPlan &plan) {
                                             return plan.lookups == 10;
                                         });
        CAPTURE(count);
        CHECK(static_cast<std::size_t>(pairs) == (count > 100 ? count : 0));
    }
}

TEST_CASE("the index finds the same on the baseline instructions") {
    // a fixed seed, so that a failure can be repeated
    Random random(41); // NOLINT(bugprone-random-generator-seed)
    SearchRules rules;
    rules.max_mismatches = 2;
    std::size_t found = 0;
    for (int round = 0; round < 50; ++round) {
        std::vector<Template> targets;
        std::vector<ReferenceTemplate> templates;
        for (int t = 0; t < 4; ++t) {
            const std::size_t length = 40 + below(random, 300);
            templates.push_back(
                {sequence(random, length, below(random, 100)), {0, length}});
            targets.emplace_back(templates.back().sequence, "template",
                                 templates.back().allowed);
        }
        const TemplateSet set(std::move(targets));
        const Primer sought(primer(random, templates, 24), "primer");
        const openprimer::SeedPlan plan = openprimer::plan_seeds(sought, rules);
        if (!plan.usable()) {
            continue;
        }
        ThreadPool pool(1);
        const openprimer::SeedIndex index(set, std::span(&plan, 1),
                                          sought.length(), rules, pool);
        std::vector<Match> chosen;
        std::vector<Match> baseline;
        index.find(sought, plan, 0, chosen);
        index.find(sought, plan, 0, baseline, true);
        CAPTURE(round);
        CHECK(chosen == baseline);
        found += chosen.size();
    }
    CHECK(found > 20);
}

TEST_CASE("a primer is looked up only where its blocks are selective") {
    SearchRules rules;
    rules.max_mismatches = 3;
    const auto plain =
        openprimer::plan_seeds(Primer("ACGTACGTACGTACGTACGT", "plain"), rules);
    REQUIRE(plain.usable());
    CHECK(plain.lookups == 4);
    CHECK(plain.load == doctest::Approx(4.0 / 1024));
    // too short for four blocks, and a block with too many variants
    CHECK(!openprimer::plan_seeds(Primer("ACG", "short"), rules).usable());
    CHECK(!openprimer::plan_seeds(Primer("NNNNNACGTACGTACG", "open"), rules)
               .usable());
    // two of five blocks: all ten pairs, with far fewer places to verify
    const auto paired = openprimer::plan_seeds(
        Primer("ACGTACGTACGTACGTACGT", "plain"), rules, 2);
    REQUIRE(paired.usable());
    CHECK(paired.lookups == 10);
    CHECK(paired.load == doctest::Approx(10.0 / 65536));
    CHECK(!openprimer::plan_seeds(Primer("ACGT", "short"), rules, 2).usable());
}

TEST_CASE("each pair of primer and template reaches the sink once") {
    const std::vector<Template> targets{{"ACACAC", "one", {0, 6}},
                                        {"GGGG", "two", {0, 4}},
                                        {"CACA", "three", {0, 4}}};
    const std::vector<Primer> primers{{"AC", "ac"}, {"G", "g"}};
    const TemplateSet set(targets);
    ThreadPool pool(1);
    std::vector<std::vector<Match>> batches;
    openprimer::search(
        primers, set, {}, pool,
        [&](unsigned, std::span<const Match> matches) {
            batches.emplace_back(matches.begin(), matches.end());
        },
        {}, openprimer::SearchMethod::scan);
    const std::vector<std::vector<Match>> expected{
        {{0, 0, 0, 0}, {0, 0, 2, 0}, {0, 0, 4, 0}},
        {{0, 2, 1, 0}},
        {{1, 1, 0, 0}, {1, 1, 1, 0}, {1, 1, 2, 0}, {1, 1, 3, 0}}};
    CHECK(batches == expected);
}

TEST_CASE("nothing to search is no error") {
    ThreadPool pool(2);
    const TemplateSet none({});
    const TemplateSet empty({Template("", "empty", {0, 0})});
    const std::vector<Primer> primers{{"ACGT", "primer"}};
    CHECK(
        all_matches(primers, none, {}, pool, SearchMethod::automatic).empty());
    CHECK(
        all_matches(primers, empty, {}, pool, SearchMethod::automatic).empty());
    CHECK(all_matches({}, empty, {}, pool, SearchMethod::automatic).empty());
}

TEST_CASE("a search can be cancelled") {
    const std::vector<Primer> primers(100, Primer("ACGTACGTACGT", "primer"));
    const TemplateSet set(
        {Template(std::string(100000, 'A'), "long", {0, 100000})});
    ThreadPool pool(2);
    for (const SearchMethod method : methods) {
        openprimer::CancelToken token;
        token.cancel();
        openprimer::Control control;
        control.cancel = &token;
        CHECK_THROWS_AS(all_matches(primers, set, {}, pool, method, control),
                        openprimer::Cancelled);
        control.cancel = nullptr;
        control.deadline = openprimer::Clock::now() - std::chrono::seconds(1);
        CHECK_THROWS_AS(all_matches(primers, set, {}, pool, method, control),
                        openprimer::TimedOut);
    }
}

TEST_CASE(
    "both searches agree with the reference on the bundled HIV templates") {
    const auto sequences = fasta(
        "tests/cpp/data/Vir/HIV-1/gag/templates/HIV1_REF_2010_gag_DNA.fasta");
    REQUIRE(sequences.size() == 170);
    std::vector<ReferenceTemplate> templates;
    for (std::size_t t = 0; t < sequences.size(); t += 17) {
        templates.push_back({sequences[t], {0, sequences[t].size() / 2}});
    }
    // primers cut from other templates, codes and all
    std::vector<std::string> primers;
    Random random(31); // NOLINT(bugprone-random-generator-seed)
    for (std::size_t t = 1; primers.size() < 40; t += 4) {
        const std::string &source = sequences[t % sequences.size()];
        const std::size_t length = 18 + below(random, 13);
        primers.push_back(
            source.substr(below(random, source.size() - length), length));
    }
    for (const std::size_t limit : {3U, 7U}) {
        SearchRules rules;
        rules.max_mismatches = limit;
        rules.region = limit == 3 ? RegionRule::within : RegionRule::ignore;
        const auto expected = reference_matches(primers, templates, rules);
        CAPTURE(limit);
        CHECK(expected.size() > 100);
        for (const SearchMethod method : methods) {
            CAPTURE(static_cast<int>(method));
            CHECK(found_by(method, primers, templates, rules, 4) == expected);
        }
    }
}

TEST_CASE("a scan of some templates finds the matches of a search on them") {
    Random random(43); // NOLINT(bugprone-random-generator-seed)
    std::vector<Template> templates;
    std::vector<ReferenceTemplate> plain;
    for (int i = 0; i < 200; ++i) {
        const std::string text = sequence(random, 30 + below(random, 400), 30);
        plain.push_back({text, Region{0, text.size()}});
        templates.emplace_back(text, "t", Region{0, text.size()});
    }
    const TemplateSet set(std::move(templates));
    SearchRules rules;
    rules.max_mismatches = 4;
    rules.required_3prime = 1;
    ThreadPool pool(3);
    std::vector<std::uint32_t> chosen;
    for (std::uint32_t t = 0; t < 200; t += 3) {
        chosen.push_back(t);
    }
    std::size_t matched = 0;
    for (int n = 0; n < 40; ++n) {
        const Primer one(primer(random, plain, 12), "p");
        std::vector<std::vector<Match>> found(pool.size());
        openprimer::scan_templates(
            one, chosen, set, rules, pool,
            [&](unsigned worker, std::span<const Match> matches) {
                found[worker].insert(found[worker].end(), matches.begin(),
                                     matches.end());
            });
        std::vector<Match> got;
        for (const auto &part : found) {
            got.insert(got.end(), part.begin(), part.end());
        }
        std::sort(got.begin(), got.end(), [](const Match &a, const Match &b) {
            return std::tie(a.template_index, a.start) <
                   std::tie(b.template_index, b.start);
        });
        std::vector<Match> expected;
        for (const Match &match :
             all_matches({one}, set, rules, pool, SearchMethod::automatic)) {
            if (match.template_index % 3 == 0) {
                expected.push_back(match);
            }
        }
        CHECK(got == expected);
        matched += got.size();
    }
    CHECK(matched > 0);
}
