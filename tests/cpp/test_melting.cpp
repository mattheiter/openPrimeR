// The melting temperatures of primers.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "core/execution.hpp"
#include "core/melting.hpp"
#include "core/sequence.hpp"
#include "core/thermo.hpp"
#include "doctest/doctest.h"

extern "C" {
#include "primer3/oligotm.h"
}

using openprimer::Melting;

namespace {

template <class T> T must(const std::optional<T> &value) {
    if (!value) {
        throw std::runtime_error("no value");
    }
    return *value;
}

constexpr std::string_view primer = "GGCCTCTCCACTTAAACCCAGG";

openprimer::ThermoConditions conditions() {
    openprimer::ThermoConditions result;
    result.monovalent = 50;
    result.divalent = 1.5;
    result.dntp = 0.8;
    result.oligo = 200;
    return result;
}

double oligotm_of(const std::string &sequence,
                  const openprimer::ThermoConditions &c) {
    return oligotm(sequence.c_str(), c.oligo, c.monovalent, c.divalent, c.dntp,
                   0, 0.6, 0, santalucia_auto, santalucia, 0)
        .Tm;
}

} // namespace

TEST_CASE("a primer melts as Primer3's oligotm and thal on its complement") {
    const auto c = conditions();
    const auto found = must(openprimer::melting(primer, c));
    CHECK(found.lowest == found.highest);
    CHECK(found.lowest ==
          doctest::Approx(oligotm_of(std::string(primer), c)).epsilon(1e-9));
    const auto direct = must(openprimer::duplex(
        primer, openprimer::reverse_complement(primer, "primer"), c));
    CHECK(found.lowest == direct.melting);
    CHECK(found.enthalpy == direct.enthalpy);
    CHECK(found.entropy == direct.entropy);
    // 22 bases with 55 % GC melt between 55 and 70 C at these conditions
    CHECK(found.lowest > 55);
    CHECK(found.lowest < 70);
}

TEST_CASE("the temperature follows the conditions in the expected direction") {
    auto c = conditions();
    const double base = must(openprimer::melting(primer, c)).lowest;
    auto more_primer = c;
    more_primer.oligo = 800;
    CHECK(must(openprimer::melting(primer, more_primer)).lowest > base);
    auto less_salt = c;
    less_salt.monovalent = 10;
    less_salt.divalent = 0;
    less_salt.dntp = 0;
    CHECK(must(openprimer::melting(primer, less_salt)).lowest < base);
    // the temperature of the conditions plays no role
    auto warm = c;
    warm.temperature = 340;
    CHECK(must(openprimer::melting(primer, warm)).lowest == base);
}

TEST_CASE("a primer that no model can melt has no temperature") {
    // thal takes up to 60 bases and oligotm up to 36: nothing is left above
    // 60, where oligotm returns an error value instead of a temperature
    const auto c = conditions();
    const std::string sixty(60, 'A');
    CHECK(openprimer::melting(sixty + "T", c) == std::nullopt);
    CHECK(openprimer::melting("GATTACAGCT" + std::string(80, 'A') + "CCGG",
                              c) == std::nullopt);
    // 60 bases are still melted by thal
    CHECK(openprimer::melting(sixty, c).has_value());
}

TEST_CASE("an ambiguous primer reports its lowest and highest variant") {
    const auto c = conditions();
    const auto found = must(openprimer::melting("GGCCTCTCCRCTTAAACCCAGG", c));
    // the two variants are a mixture: each is at half the concentration
    auto half = c;
    half.oligo /= 2;
    const double with_a =
        must(openprimer::melting("GGCCTCTCCACTTAAACCCAGG", half)).lowest;
    const double with_g =
        must(openprimer::melting("GGCCTCTCCGCTTAAACCCAGG", half)).lowest;
    CHECK(found.lowest == std::min(with_a, with_g));
    CHECK(found.highest == std::max(with_a, with_g));
    CHECK(found.lowest < found.highest);
    // the energies belong to the variant with the lowest temperature
    const auto weakest = must(openprimer::melting(
        with_a < with_g ? "GGCCTCTCCACTTAAACCCAGG" : "GGCCTCTCCGCTTAAACCCAGG",
        half));
    CHECK(found.enthalpy == weakest.enthalpy);
}

TEST_CASE("lower case is read, and unusable primers are reported") {
    const auto c = conditions();
    CHECK(must(openprimer::melting("ggcctctccacttaaacccagg", c)).lowest ==
          must(openprimer::melting(primer, c)).lowest);
    CHECK_FALSE(openprimer::melting("", c));
    // 4^6 variants are more than the limit of variants
    CHECK_FALSE(openprimer::melting("NNNNNNGGCCTCTCCACTTAAACC", c));
    CHECK_THROWS_AS(openprimer::melting("GGCCTCTCXACTTAAACC", c),
                    std::invalid_argument);
}

TEST_CASE("an invalid symbol in a batch names the primer") {
    const auto c = conditions();
    openprimer::ThreadPool pool(2);
    const std::vector<std::string_view> primers = {"CAGGTGCAGCTGGTGCAG",
                                                   "CAGGTGCAGCTXGTGCAG"};
    try {
        openprimer::melting_temperatures(primers, c, pool);
        FAIL("an invalid symbol must throw");
    } catch (const std::invalid_argument &problem) {
        CHECK(std::string(problem.what()).find("query 2") != std::string::npos);
    }
}

TEST_CASE("every distinct sequence is computed once and results keep order") {
    const auto c = conditions();
    openprimer::ThreadPool pool(3);
    const std::vector<std::string_view> primers = {primer,
                                                   "",
                                                   "CAGGTGCAGCTGGTGCAG",
                                                   primer,
                                                   "GGCCTCTCCRCTTAAACCCAGG",
                                                   "CAGGTGCAGCTGGTGCAG"};
    const auto found = openprimer::melting_temperatures(primers, c, pool);
    REQUIRE(found.size() == primers.size());
    openprimer::ThreadPool one(1);
    const auto again = openprimer::melting_temperatures(primers, c, one);
    for (std::size_t i = 0; i < primers.size(); ++i) {
        const auto single = openprimer::melting(primers[i], c);
        const auto here = found[i];
        const auto there = again[i]; // the same for any number of threads
        REQUIRE(here.has_value() == single.has_value());
        REQUIRE(there.has_value() == single.has_value());
        if (single && here && there) {
            CHECK(here->lowest == single->lowest);
            CHECK(here->highest == single->highest);
            CHECK(there->lowest == single->lowest);
        }
    }
}
