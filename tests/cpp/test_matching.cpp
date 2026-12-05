// The matching rules as hand-checked cases for the reference matcher, and the
// helpers of core/matching.hpp against it.

#include <cstdint>
#include <random>
#include <string>
#include <vector>

#include "core/matching.hpp"
#include "doctest/doctest.h"
#include "reference_matcher.hpp"

using openprimer::Match;
using openprimer::Region;
using openprimer::RegionRule;
using openprimer::SearchRules;
using openprimer::testing::reference_matches;
using openprimer::testing::ReferenceTemplate;

namespace {

// the starts at which one primer matches one template
std::vector<std::uint32_t> starts(const std::string &primer,
                                  const std::string &sequence,
                                  const SearchRules &rules,
                                  Region allowed = {0, 1000}) {
    std::vector<std::uint32_t> result;
    for (const Match &match :
         reference_matches({primer}, {{sequence, allowed}}, rules)) {
        result.push_back(match.start);
    }
    return result;
}

using Starts = std::vector<std::uint32_t>;

} // namespace

TEST_CASE("an exact primer is found at every site, also overlapping ones") {
    CHECK(starts("ACG", "TTACGACGT", {}) == Starts{2, 5});
    CHECK(starts("AAA", "AAAAA", {}) == Starts{0, 1, 2});
    CHECK(starts("acg", "ttACg", {}) == Starts{2});
}

TEST_CASE("substitutions count up to the limit, and their positions are told") {
    SearchRules rules;
    rules.max_mismatches = 2;
    const auto found = reference_matches({"ACGTA"}, {{"TCGTT", {0, 5}}}, rules);
    REQUIRE(found.size() == 1);
    CHECK(found.front().mismatches == 0b10001U);
    rules.max_mismatches = 1;
    CHECK(starts("ACGTA", "TCGTT", rules).empty());
}

TEST_CASE("there are no insertions or deletions") {
    SearchRules rules;
    rules.max_mismatches = 1;
    // one base too many in the template shifts everything after it
    CHECK(starts("ACGTACGT", "ACGTTACGT", rules).empty());
    CHECK(starts("ACGTACGT", "ACGACGT", rules).empty());
}

TEST_CASE("a primer does not hang over the ends of a template") {
    SearchRules rules;
    rules.max_mismatches = 2;
    rules.region = RegionRule::ignore;
    CHECK(starts("GGACG", "ACGTT", rules).empty());
    CHECK(starts("ACGTTA", "ACGTT", rules).empty());
    CHECK(starts("ACGTT", "ACGTT", rules) == Starts{0});
}

TEST_CASE("codes match if they share a base, on both sides") {
    CHECK(starts("R", "ACGTY", {}) == Starts{0, 2});
    CHECK(starts("A", "RMWDHVN", {}) == Starts{0, 1, 2, 3, 4, 5, 6});
    CHECK(starts("A", "YSKBCGT", {}).empty());
    CHECK(starts("R", "Y", {}).empty());
    CHECK(starts("N", "AY", {}) == Starts{0, 1});
}

TEST_CASE("a degenerate primer matches where one of its variants does") {
    // ARR stands for AAA, AAG, AGA and AGG
    CHECK(starts("ARR", "AGATAAGTATA", {}) == Starts{0, 4});
}

TEST_CASE("windows with many N are not sites") {
    SearchRules rules;
    CHECK(starts("ACGTA", "ANNTA", rules) == Starts{0});
    CHECK(starts("ACGTA", "ANNNA", rules).empty());
    rules.max_template_n = 3;
    CHECK(starts("ACGTA", "ANNNA", rules) == Starts{0});
    rules.max_template_n = 0;
    CHECK(starts("ACGTA", "ACGTN", rules).empty());
    // other ambiguity codes are not counted
    CHECK(starts("ACGTA", "AMRKA", rules) == Starts{0});
    // an N of the primer is no N of the template
    CHECK(starts("NNNNN", "ACGTA", rules) == Starts{0});
}

TEST_CASE("positions at the 3' end can be required to match") {
    SearchRules rules;
    rules.max_mismatches = 1;
    rules.required_3prime = 0b1U; // the last base
    CHECK(starts("ACGT", "ACGA", rules).empty());
    CHECK(starts("ACGT", "ACCT", rules) == Starts{0});
    CHECK(starts("ACGT", "TCGT", rules) == Starts{0});
    rules.required_3prime = 0b101U; // the last and the third from the end
    CHECK(starts("ACGT", "AAGT", rules).empty());
    CHECK(starts("ACGT", "ACAT", rules) == Starts{0});
    // positions past the 5' end of a short primer are ignored
    rules.required_3prime = std::uint64_t{1} << 10U;
    CHECK(starts("ACGT", "TCGT", rules) == Starts{0});
}

TEST_CASE("within asks for the whole primer in the allowed region") {
    const SearchRules rules; // within
    CHECK(starts("AA", "AAAAAAAA", rules, {2, 6}) == Starts{2, 3, 4});
    CHECK(starts("AAAAA", "AAAAAAAA", rules, {2, 6}).empty());
    CHECK(starts("AA", "AAAAAAAA", rules, {3, 3}).empty());
}

TEST_CASE("overlap asks for one primer position in the allowed region") {
    SearchRules rules;
    rules.region = RegionRule::overlap;
    CHECK(starts("AAA", "AAAAAAAA", rules, {4, 5}) == Starts{2, 3, 4});
    CHECK(starts("AA", "AAAAAAAA", rules, {0, 1}) == Starts{0});
    CHECK(starts("AA", "AAAAAAAA", rules, {7, 8}) == Starts{6});
    CHECK(starts("AA", "AAAAAAAA", rules, {3, 3}).empty());
    rules.region = RegionRule::ignore;
    CHECK(starts("AA", "AAAA", rules, {3, 3}) == Starts{0, 1, 2});
}

TEST_CASE("matches are ordered by primer, template and start") {
    const std::vector<ReferenceTemplate> templates{{"ACAC", {0, 4}},
                                                   {"CAC", {0, 3}}};
    const auto found = reference_matches({"C", "AC"}, templates, {});
    const std::vector<Match> expected{{0, 0, 1, 0}, {0, 0, 3, 0}, {0, 1, 0, 0},
                                      {0, 1, 2, 0}, {1, 0, 0, 0}, {1, 0, 2, 0},
                                      {1, 1, 1, 0}};
    CHECK(found == expected);
}

TEST_CASE("the start range agrees with the reference for every region") {
    for (const auto rule :
         {RegionRule::within, RegionRule::overlap, RegionRule::ignore}) {
        for (std::size_t length = 0; length <= 8; ++length) {
            for (std::size_t primer = 1; primer <= 9; ++primer) {
                for (std::size_t begin = 0; begin <= length; ++begin) {
                    for (std::size_t end = begin; end <= length; ++end) {
                        SearchRules rules;
                        rules.region = rule;
                        const auto found = starts(std::string(primer, 'A'),
                                                  std::string(length, 'A'),
                                                  rules, {begin, end});
                        const Region range = openprimer::start_range(
                            length, {begin, end}, primer, rule);
                        Starts expected;
                        for (auto at = range.begin; at < range.end; ++at) {
                            expected.push_back(static_cast<std::uint32_t>(at));
                        }
                        CHECK(found == expected);
                    }
                }
            }
        }
    }
}

TEST_CASE("required positions are counted from the 3' end") {
    using openprimer::required_positions;
    CHECK(required_positions(0, 20) == 0);
    CHECK(required_positions(0b1U, 4) == 0b1000U);
    CHECK(required_positions(0b101U, 4) == 0b1010U);
    CHECK(required_positions(0b10000U, 4) == 0);
    CHECK(required_positions(0b1U, 64) == std::uint64_t{1} << 63U);
    CHECK(required_positions(~std::uint64_t{0}, 64) == ~std::uint64_t{0});
    CHECK(required_positions(~std::uint64_t{0}, 3) == 0b111U);

    // a fixed seed, so that a failure can be repeated
    std::mt19937_64 random(11); // NOLINT(bugprone-random-generator-seed)
    for (int round = 0; round < 200; ++round) {
        const std::size_t length = 1 + random() % 64;
        const std::uint64_t mask = random();
        const std::uint64_t positions = required_positions(mask, length);
        for (std::size_t i = 0; i < length; ++i) {
            CHECK(((positions >> i) & 1U) == ((mask >> (length - 1 - i)) & 1U));
        }
    }
}
