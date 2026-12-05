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
#include <utility>
#include <vector>

#include "core/scan.hpp"
#include "doctest/doctest.h"
#include "reference_matcher.hpp"

using openprimer::Match;
using openprimer::Primer;
using openprimer::Region;
using openprimer::RegionRule;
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

std::vector<Match> by_scan(const std::vector<std::string> &primers,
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
    return openprimer::scan_matches(encoded, set, rules, pool);
}

SearchRules random_rules(Random &random) {
    SearchRules rules;
    const std::size_t limits[] = {0, 1, 2, 3, 4, 5, 7, 8, 12, 16, 31, 64, 1000};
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

TEST_CASE("the scan agrees with the reference on random sequences") {
    // a fixed seed, so that a failure can be repeated
    Random random(23); // NOLINT(bugprone-random-generator-seed)
    std::size_t found = 0;
    for (int round = 0; round < 150; ++round) {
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
        CHECK(by_scan(primers, templates, rules, 1) == expected);
    }
    CHECK(found > 10000);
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
        const auto found = by_scan({original}, templates, rules, 1);
        CAPTURE(limit);
        REQUIRE(found.size() == std::min<std::size_t>(limit + 1, 65));
        CHECK(found.back().template_index == found.size() - 1);
    }
}

TEST_CASE("the scan gives the same matches for any number of threads") {
    Random random(5); // NOLINT(bugprone-random-generator-seed)
    std::vector<ReferenceTemplate> templates;
    templates.reserve(40);
    for (int t = 0; t < 40; ++t) {
        templates.push_back({sequence(random, 200, 20), {0, 200}});
    }
    std::vector<std::string> primers;
    primers.reserve(200);
    for (int p = 0; p < 200; ++p) {
        primers.push_back(primer(random, templates, 22));
    }
    SearchRules rules;
    rules.max_mismatches = 4;
    const auto expected = by_scan(primers, templates, rules, 1);
    CHECK(!expected.empty());
    for (const unsigned threads : {2U, 3U, 8U}) {
        CAPTURE(threads);
        CHECK(by_scan(primers, templates, rules, threads) == expected);
    }
}

TEST_CASE("each pair of primer and template reaches the sink once") {
    const std::vector<Template> targets{{"ACACAC", "one", {0, 6}},
                                        {"GGGG", "two", {0, 4}},
                                        {"CACA", "three", {0, 4}}};
    const std::vector<Primer> primers{{"AC", "ac"}, {"G", "g"}};
    const TemplateSet set(targets);
    ThreadPool pool(1);
    std::vector<std::vector<Match>> batches;
    openprimer::scan(primers, set, {}, pool,
                     [&](unsigned, std::span<const Match> matches) {
                         batches.emplace_back(matches.begin(), matches.end());
                     });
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
    CHECK(openprimer::scan_matches(primers, none, {}, pool).empty());
    CHECK(openprimer::scan_matches(primers, empty, {}, pool).empty());
    CHECK(openprimer::scan_matches({}, empty, {}, pool).empty());
}

TEST_CASE("the scan can be cancelled") {
    const std::vector<Primer> primers(100, Primer("ACGTACGTACGT", "primer"));
    const TemplateSet set(
        {Template(std::string(100000, 'A'), "long", {0, 100000})});
    ThreadPool pool(2);
    openprimer::CancelToken token;
    token.cancel();
    openprimer::Control control;
    control.cancel = &token;
    CHECK_THROWS_AS(openprimer::scan_matches(primers, set, {}, pool, control),
                    openprimer::Cancelled);
    control.cancel = nullptr;
    control.deadline = openprimer::Clock::now() - std::chrono::seconds(1);
    CHECK_THROWS_AS(openprimer::scan_matches(primers, set, {}, pool, control),
                    openprimer::TimedOut);
}

TEST_CASE("the scan agrees with the reference on the bundled HIV templates") {
    const auto sequences = fasta(
        "inst/extdata/Vir/HIV-1/gag/templates/HIV1_REF_2010_gag_DNA.fasta");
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
        CHECK(by_scan(primers, templates, rules, 4) == expected);
    }
}
