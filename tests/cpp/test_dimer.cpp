// The dimers of primers.

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "core/dimer.hpp"
#include "core/execution.hpp"
#include "core/thermo.hpp"
#include "doctest/doctest.h"

using openprimer::Dimer;

namespace {

openprimer::ThermoConditions conditions() {
    openprimer::ThermoConditions result;
    result.monovalent = 50;
    result.divalent = 1.5;
    result.dntp = 0.8;
    result.oligo = 200;
    return result;
}

Dimer must(const std::optional<Dimer> &value) {
    if (!value) {
        throw std::runtime_error("no value");
    }
    return *value;
}

constexpr std::string_view forward = "CAGGTGCAGCTGGTGGAGTC";
constexpr std::string_view complement = "GACTCCACCAGCTGCACCTG";

} // namespace

TEST_CASE("a dimer has thal's free energy, in kcal/mol") {
    const auto c = conditions();
    const Dimer found = must(openprimer::dimer(forward, complement, c));
    const auto direct = openprimer::duplex(forward, complement, c);
    REQUIRE(direct.has_value());
    CHECK(found.free_energy ==
          direct.value_or(openprimer::Structure{}).free_energy / 1000);
    CHECK(found.free_energy < -20);
    CHECK(found.text.empty());
}

TEST_CASE("the order of the primers does not matter") {
    const auto c = conditions();
    std::mt19937 random(11); // NOLINT(bugprone-random-generator-seed)
    for (int i = 0; i < 300; ++i) {
        std::string a(15 + random() % 15, 'A');
        std::string b(15 + random() % 15, 'A');
        for (char &base : a) {
            base = "ACGT"[random() % 4];
        }
        for (char &base : b) {
            base = "ACGT"[random() % 4];
        }
        INFO(a << " " << b);
        CHECK(must(openprimer::dimer(a, b, c)).free_energy ==
              doctest::Approx(must(openprimer::dimer(b, a, c)).free_energy)
                  .epsilon(1e-9));
    }
}

TEST_CASE("a primer without partner has no dimer") {
    const auto c = conditions();
    CHECK(must(openprimer::dimer("AAAAAAAAAAAAAAAA", "AAAAAAAAAAAAAAAA", c))
              .free_energy == 0);
    // a palindrome pairs with itself
    CHECK(must(openprimer::dimer("GCGCGCGCGCGCGCGC", "GCGCGCGCGCGCGCGC", c))
              .free_energy < -10);
}

TEST_CASE("the structure is shown in three lines") {
    const auto c = conditions();
    const Dimer found = must(openprimer::dimer(forward, complement, c, true));
    CHECK(found.free_energy ==
          must(openprimer::dimer(forward, complement, c)).free_energy);
    // the lines are aligned, with spaces in front
    std::vector<std::string> lines;
    std::string rest = found.text;
    for (std::size_t at; (at = rest.find('\n')) != std::string::npos;) {
        lines.push_back(rest.substr(0, at));
        rest.erase(0, at + 1);
    }
    lines.push_back(rest);
    REQUIRE(lines.size() == 3);
    CHECK(lines[0].find("CAGGTGCAGCTGGTGGAGTC") != std::string::npos);
    CHECK(lines[2].find("GTCCACGTCGACCACCTCAG") != std::string::npos);
    CHECK(std::count(lines[1].begin(), lines[1].end(), '|') == 20);
    CHECK(lines[0].find("CAGG") == lines[1].find('|'));
    // a partial dimer: the bars lie below the paired bases
    const Dimer partial =
        must(openprimer::dimer(forward, "TTTTACGTTGGAAC", c, true));
    CHECK(partial.text.find('|') != std::string::npos);
    CHECK(partial.text.find('\n') != std::string::npos);
}

TEST_CASE("the worst variant of ambiguous primers counts") {
    const auto c = conditions();
    const std::string a = "CAGGTGCAGCTGGTGGAGTC";
    const std::string partner = "GACTCCACCAGCTGCACCTG";
    const double exact = must(openprimer::dimer(a, partner, c)).free_energy;
    // R reads A or G: the first variant is the exact one
    const std::string mixed = "CAGGTGCAGCTGGTGGAGTR";
    const std::string plain = "CAGGTGCAGCTGGTGGAGTA";
    const double with_a =
        must(openprimer::dimer(plain, partner, c)).free_energy;
    const double with_g =
        must(openprimer::dimer("CAGGTGCAGCTGGTGGAGTG", partner, c)).free_energy;
    CHECK(must(openprimer::dimer(mixed, partner, c)).free_energy ==
          std::min(with_a, with_g));
    CHECK(exact <= with_a);
    // self dimer: each pair of variants once
    const double self = must(openprimer::dimer(mixed, mixed, c)).free_energy;
    const double ab =
        must(openprimer::dimer(plain, "CAGGTGCAGCTGGTGGAGTG", c)).free_energy;
    CHECK(self <= ab);
}

TEST_CASE("the order of degenerate primers does not matter either") {
    const auto c = conditions();
    std::mt19937 random(17); // NOLINT(bugprone-random-generator-seed)
    const std::string symbols = "ACGTRYSWKM";
    for (int i = 0; i < 60; ++i) {
        std::string a(16 + random() % 8, 'A');
        std::string b(16 + random() % 8, 'A');
        for (char &base : a) {
            base = symbols[random() % symbols.size()];
        }
        for (char &base : b) {
            base = symbols[random() % symbols.size()];
        }
        INFO(a << " " << b);
        const auto ab = openprimer::dimer(a, b, c);
        const auto ba = openprimer::dimer(b, a, c);
        REQUIRE(ab.has_value() == ba.has_value());
        if (ab && ba) {
            CHECK(ab->free_energy ==
                  doctest::Approx(ba->free_energy).epsilon(1e-9));
        }
    }
}

TEST_CASE("a stop signal ends the search over the variants") {
    const auto c = conditions();
    // 2^6 variants for each: 4,096 pairs
    const std::string many = "RYRYRYGGCCTCTCCACTTAAACC";
    const openprimer::Control control;
    std::atomic<bool> stop{true};
    const openprimer::StopSignal signal(stop, control);
    CHECK_FALSE(openprimer::dimer(many, many, c, false, &signal));
    stop = false;
    const openprimer::StopSignal running(stop, control);
    CHECK(openprimer::dimer(many, many, c, false, &running));
}

TEST_CASE("an invalid symbol in a batch names the query") {
    const auto c = conditions();
    const std::vector<openprimer::DimerQuery> queries = {
        {forward, complement}, {forward, forward}, {"GGCCTXTCC", forward}};
    openprimer::ThreadPool pool(2);
    try {
        openprimer::dimers(queries, c, false, pool);
        FAIL("an invalid symbol must throw");
    } catch (const std::invalid_argument &problem) {
        CHECK(std::string(problem.what()).find("query 3") != std::string::npos);
    }
}

TEST_CASE("unusable primers have no value") {
    const auto c = conditions();
    CHECK_FALSE(openprimer::dimer("", forward, c));
    CHECK_FALSE(openprimer::dimer(forward, std::string(61, 'A'), c));
    // 4^5 variants for each: more than the pairs that are checked
    CHECK_FALSE(openprimer::dimer("NNNNNGGCCTCTCCACTTAAACC",
                                  "NNNNNGGCCTCTCCACTTAAACC", c));
    CHECK_THROWS_AS(openprimer::dimer("GGCCTCTCXACTTAAACC", forward, c),
                    std::invalid_argument);
}

TEST_CASE("distinct pairs are computed once and results keep order") {
    const auto c = conditions();
    const std::vector<openprimer::DimerQuery> queries = {{forward, complement},
                                                         {"", forward},
                                                         {complement, forward},
                                                         {forward, forward},
                                                         {forward, complement}};
    openprimer::ThreadPool pool(3);
    openprimer::ThreadPool one(1);
    const auto found = openprimer::dimers(queries, c, false, pool);
    const auto again = openprimer::dimers(queries, c, false, one);
    REQUIRE(found.size() == queries.size());
    for (std::size_t i = 0; i < queries.size(); ++i) {
        const auto single =
            openprimer::dimer(queries[i].first, queries[i].second, c);
        const std::optional<Dimer> &here = found[i];
        const std::optional<Dimer> &there = again[i];
        REQUIRE(here.has_value() == single.has_value());
        REQUIRE(there.has_value() == single.has_value());
        if (single && here && there) {
            CHECK(here->free_energy ==
                  doctest::Approx(single->free_energy).epsilon(1e-9));
            CHECK(there->free_energy == here->free_energy);
        }
    }
    // with structures, the order of the two strands is kept
    const auto drawn = openprimer::dimers(queries, c, true, pool);
    const Dimer first = must(drawn[0]);
    const Dimer reversed = must(drawn[2]);
    CHECK(first.text != reversed.text);
}

TEST_CASE("a dimer with a paired 3' end is one that could be extended") {
    const auto c = conditions();
    // the second primer is the complement of the 5' part of the first
    const std::string first = "GCGGCAGCGCAAAAAAAA";
    const std::string second = "GCGCTGCCGC";
    const double any = must(openprimer::dimer(first, second, c)).free_energy;
    const double ours =
        must(openprimer::dimer(first, second, c, false, nullptr, true))
            .free_energy;
    const double theirs =
        must(openprimer::dimer(second, first, c, false, nullptr, true))
            .free_energy;
    CHECK(theirs == doctest::Approx(any).epsilon(1e-6));
    CHECK(ours > any + 5);
}

TEST_CASE("an unpaired base of a tail pairs with nothing") {
    const auto c = conditions();
    openprimer::ThreadPool pool(1);
    // the complement of the first primer behind eight unpaired bases
    const std::string plain(complement);
    const std::string tailed = "ACGTACGT........" + plain;
    const std::string filled = "ACGTACGTAAAAAAAA" + plain;
    const Dimer found = must(openprimer::dimer(forward, tailed, c, true));
    // as variants, eight unpaired bases would be too many pairs
    CHECK(found.free_energy < -20);
    CHECK(found.text.find('.') == std::string::npos);
    CHECK(found.free_energy >=
          must(openprimer::dimer(forward, filled, c)).free_energy - 1e-9);
    // nothing but unpaired bases
    CHECK(must(openprimer::dimer(forward, "........", c)).free_energy == 0);
}
