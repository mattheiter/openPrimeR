// The hairpins of primers.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "core/execution.hpp"
#include "core/hairpin.hpp"
#include "core/thermo.hpp"
#include "doctest/doctest.h"

using openprimer::PrimerHairpin;

namespace {

openprimer::ThermoConditions conditions(double celsius = 55) {
    openprimer::ThermoConditions result;
    result.monovalent = 50;
    result.divalent = 1.5;
    result.dntp = 0.8;
    result.oligo = 200;
    result.temperature = celsius + 273.15;
    return result;
}

PrimerHairpin must(const std::optional<PrimerHairpin> &value) {
    if (!value) {
        throw std::runtime_error("no value");
    }
    return *value;
}

} // namespace

TEST_CASE("a hairpin has thal's free energy, in kcal/mol") {
    const auto c = conditions(37);
    // a stem of 8 pairs and a loop of 4
    const std::string strand = "GGGGCCCCAAAAGGGGCCCC";
    const PrimerHairpin found = must(openprimer::primer_hairpin(strand, c));
    const auto direct = openprimer::hairpin(strand, c);
    REQUIRE(direct.has_value());
    CHECK(found.free_energy ==
          direct.value_or(openprimer::Structure{}).free_energy / 1000);
    CHECK(found.free_energy < -5);
    CHECK(found.pairs.empty());
}

TEST_CASE("the structure is the dot-bracket notation of the pairs") {
    const auto c = conditions(37);
    const PrimerHairpin found =
        must(openprimer::primer_hairpin("GGGGCCCCAAAAGGGGCCCC", c, true));
    CHECK(found.pairs == "((((((((....))))))))");
    // the energy does not depend on whether the structure is drawn
    CHECK(found.free_energy ==
          must(openprimer::primer_hairpin("GGGGCCCCAAAAGGGGCCCC", c))
              .free_energy);
    // a stem with a mismatch and a loop
    const PrimerHairpin mismatch =
        must(openprimer::primer_hairpin("CCGCAGTAAGCTGCGG", c, true));
    CHECK(mismatch.pairs.size() == 16);
    const auto opening =
        std::count(mismatch.pairs.begin(), mismatch.pairs.end(), '(');
    const auto closing =
        std::count(mismatch.pairs.begin(), mismatch.pairs.end(), ')');
    CHECK(opening == closing);
    CHECK(opening >= 3);
}

TEST_CASE("pairs are brackets that match") {
    const auto c = conditions(37);
    const std::vector<std::string> primers = {
        "ATGGAGTTTGGGCTGAGCTGG", "CAGGTGCAGCTGGTGGAGTCTGG",
        "CACCTGTGGTTCTTCCTCCTCC", "GAGGTGCAGCTGGTGGAGTCTGG",
        "TGAGGAGACGGTGACCAGGGT"};
    for (const std::string &primer : primers) {
        const PrimerHairpin found =
            must(openprimer::primer_hairpin(primer, c, true));
        REQUIRE(found.pairs.size() == primer.size());
        int depth = 0;
        for (const char symbol : found.pairs) {
            depth += symbol == '(' ? 1 : symbol == ')' ? -1 : 0;
            CHECK(depth >= 0);
        }
        CHECK(depth == 0);
        // a structure has pairs, and none means 0
        const bool paired = found.pairs.find('(') != std::string::npos;
        CHECK(paired == (found.free_energy < 0));
    }
}

TEST_CASE("without a structure the free energy is 0") {
    const auto c = conditions(55);
    const PrimerHairpin found =
        must(openprimer::primer_hairpin("AAAAAAAAAAAAAAAAAAAA", c, true));
    CHECK(found.free_energy == 0);
    CHECK(found.pairs == std::string(20, '.'));
    // hairpins weaken with temperature
    const double cold =
        must(openprimer::primer_hairpin("GGGGCCCCAAAAGGGGCCCC", conditions(25)))
            .free_energy;
    const double hot =
        must(openprimer::primer_hairpin("GGGGCCCCAAAAGGGGCCCC", conditions(70)))
            .free_energy;
    CHECK(cold < hot);
}

TEST_CASE("an ambiguous primer has its most stable variant") {
    const auto c = conditions(37);
    const double with_c =
        must(openprimer::primer_hairpin("GGGGCCCCAAAAGGGGCCCC", c)).free_energy;
    const double with_a =
        must(openprimer::primer_hairpin("GGGGCCCCAAAAGGGGACCC", c)).free_energy;
    const double ambiguous =
        must(openprimer::primer_hairpin("GGGGCCCCAAAAGGGGMCCC", c)).free_energy;
    CHECK(ambiguous == std::min(with_c, with_a));
    CHECK(with_c < with_a);
}

TEST_CASE("unusable primers have no value") {
    const auto c = conditions();
    CHECK_FALSE(openprimer::primer_hairpin("", c));
    CHECK_FALSE(openprimer::primer_hairpin(std::string(61, 'A'), c));
    CHECK_FALSE(openprimer::primer_hairpin("NNNNNNGGCCTCTCCACTTAAACC", c));
    CHECK_THROWS_AS(openprimer::primer_hairpin("GGCCTCTCXACTTAAACC", c),
                    std::invalid_argument);
}

TEST_CASE("distinct queries are computed once and results keep order") {
    const auto c = conditions();
    const std::vector<openprimer::HairpinQuery> queries = {
        {"GGGGCCCCAAAAGGGGCCCC", 328.15},
        {"", 328.15},
        {"GGGGCCCCAAAAGGGGCCCC", 310.15},
        {"GGGGCCCCAAAAGGGGCCCC", 328.15},
        {"CAGGTGCAGCTGGTGGAGTC", 328.15}};
    openprimer::ThreadPool pool(3);
    openprimer::ThreadPool one(1);
    const auto found = openprimer::primer_hairpins(queries, c, true, pool);
    const auto again = openprimer::primer_hairpins(queries, c, true, one);
    REQUIRE(found.size() == queries.size());
    for (std::size_t i = 0; i < queries.size(); ++i) {
        auto own = c;
        own.temperature = queries[i].temperature;
        const auto single =
            openprimer::primer_hairpin(queries[i].primer, own, true);
        const std::optional<PrimerHairpin> &here = found[i];
        const std::optional<PrimerHairpin> &there = again[i];
        REQUIRE(here.has_value() == single.has_value());
        REQUIRE(there.has_value() == single.has_value());
        if (single && here && there) {
            CHECK(here->free_energy == single->free_energy);
            CHECK(here->pairs == single->pairs);
            CHECK(there->free_energy == single->free_energy);
        }
    }
    REQUIRE(found[0].has_value());
    REQUIRE(found[2].has_value());
    const PrimerHairpin warm = must(found[0]);
    const PrimerHairpin cold = must(found[2]);
    CHECK(warm.free_energy > cold.free_energy);
}

TEST_CASE("an invalid symbol in a batch names the query") {
    const auto c = conditions();
    const std::vector<openprimer::HairpinQuery> queries = {
        {"GGGGCCCCAAAAGGGGCCCC", 310.15}, {"GGGGCCXCAAAAGGGGCCCC", 310.15}};
    openprimer::ThreadPool pool(2);
    try {
        openprimer::primer_hairpins(queries, c, false, pool);
        FAIL("an invalid symbol must throw");
    } catch (const std::invalid_argument &problem) {
        CHECK(std::string(problem.what()).find("query 2") != std::string::npos);
    }
}

TEST_CASE("the structure of random primers is always read") {
    const auto c = conditions(37);
    std::mt19937 random(7); // NOLINT(bugprone-random-generator-seed)
    std::size_t folded = 0;
    for (int i = 0; i < 600; ++i) {
        std::string primer(18 + random() % 13, 'A');
        for (char &base : primer) {
            base = "ACGT"[random() % 4];
        }
        const PrimerHairpin found =
            must(openprimer::primer_hairpin(primer, c, true));
        const bool paired = found.pairs.find('(') != std::string::npos;
        INFO(primer);
        // a drawing that cannot be read would show as a fold without pairs
        CHECK(paired == (found.free_energy < 0));
        folded += paired ? 1 : 0;
        CHECK(found.free_energy ==
              must(openprimer::primer_hairpin(primer, c)).free_energy);
    }
    CHECK(folded > 60);
}
