#include "core/sequence.hpp"
#include "core/string_properties.hpp"
#include "doctest/doctest.h"

#include <algorithm>
#include <random>
#include <string>
#include <vector>

using openprimer::InvalidSequence;
using openprimer::string_properties;
using openprimer::StringProperties;

namespace {

bool is_gc(char base) { return base == 'G' || base == 'C'; }

// every sequence a degenerate one stands for
std::vector<std::string> variants(const std::string &sequence) {
    std::vector<std::string> result{""};
    for (const char symbol : sequence) {
        std::vector<std::string> longer;
        for (const char base : std::string("ACGT")) {
            if ((openprimer::base_mask(symbol) & openprimer::base_mask(base)) !=
                0) {
                for (const auto &prefix : result) {
                    longer.push_back(prefix + base);
                }
            }
        }
        result = std::move(longer);
    }
    return result;
}

// the definitions, spelled out on plain sequences
StringProperties by_definition(const std::string &sequence) {
    StringProperties result;
    result.length = sequence.size();
    std::size_t shortest = 99;
    std::size_t longest = 0;
    double ratios = 0;
    const auto all = variants(sequence);
    for (const auto &plain : all) {
        std::size_t clamp = 0;
        while (clamp < 5 && clamp < plain.size() &&
               is_gc(plain[plain.size() - 1 - clamp])) {
            ++clamp;
        }
        shortest = std::min(shortest, clamp);
        longest = std::max(longest, clamp);
        if (!plain.empty()) {
            ratios += static_cast<double>(
                          std::count_if(plain.begin(), plain.end(), is_gc)) /
                      static_cast<double>(plain.size());
        }
        for (std::size_t i = 0; i < plain.size(); ++i) {
            std::size_t run = 1;
            while (i + run < plain.size() && plain[i + run] == plain[i]) {
                ++run;
            }
            result.runs = std::max(result.runs, run);
            std::size_t copies = 0;
            while (i + 2 * copies + 1 < plain.size() &&
                   plain.compare(i + 2 * copies, 2, plain, i, 2) == 0) {
                ++copies;
            }
            result.repeats = std::max(result.repeats, copies);
        }
    }
    result.gc_clamp = longest > 3 ? longest : shortest;
    result.gc_ratio = ratios / static_cast<double>(all.size());
    return result;
}

} // namespace

TEST_CASE("string properties of plain primers") {
    CHECK(string_properties("CAGAC", "p").gc_clamp == 1);
    CHECK(string_properties("CAGACCG", "p").gc_clamp == 3);
    CHECK(string_properties("CAGACCGA", "p").gc_clamp == 0);
    CHECK(string_properties("AGCGCGCG", "p").gc_clamp == 5);
    CHECK(string_properties("cgactacg", "p").gc_ratio == 0.625);
    CHECK(string_properties("ATATATAT", "p").repeats == 4);
    CHECK(string_properties("TCGCGCG", "p").repeats == 3);
    CHECK(string_properties("AAAAA", "p").repeats == 2);
    CHECK(string_properties("T", "p").repeats == 0);
    CHECK(string_properties("TAAAAGG", "p").runs == 4);
}

TEST_CASE("empty and invalid sequences") {
    const StringProperties empty = string_properties("", "p");
    CHECK(empty.length == 0);
    CHECK(empty.gc_clamp == 0);
    CHECK(empty.gc_ratio == 0);
    CHECK(empty.runs == 0);
    CHECK(empty.repeats == 0);
    CHECK_THROWS_AS(string_properties("AC-G", "p"), InvalidSequence);
}

TEST_CASE("degenerate primers agree with their expanded variants") {
    std::mt19937 generator(4); // NOLINT: a fixed seed repeats the test
    const std::string plain = "ACGT";
    const std::string codes = "RYSWKMBDHVN";
    std::uniform_int_distribution<std::size_t> length(0, 24);
    for (int repeat = 0; repeat < 3000; ++repeat) {
        std::string sequence(length(generator), 'A');
        int ambiguous = 0;
        for (char &symbol : sequence) {
            // many G and C towards the end, and at most five ambiguous codes
            if (ambiguous < 5 && generator() % 4 == 0) {
                symbol = codes[generator() % codes.size()];
                ++ambiguous;
            } else {
                symbol = plain[generator() % (repeat % 2 == 0 ? 4 : 2) +
                               (repeat % 2 == 0 ? 0 : 1)];
            }
        }
        CAPTURE(sequence);
        const StringProperties computed = string_properties(sequence, "p");
        const StringProperties expected = by_definition(sequence);
        REQUIRE(computed.gc_clamp == expected.gc_clamp);
        REQUIRE(computed.gc_ratio == doctest::Approx(expected.gc_ratio));
        REQUIRE(computed.runs == expected.runs);
        REQUIRE(computed.repeats == expected.repeats);
    }
}
