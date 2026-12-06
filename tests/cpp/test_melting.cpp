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

namespace {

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
    const auto found = openprimer::melting(primer, c);
    REQUIRE(found);
    CHECK(found.value().lowest == found.value().highest);
    CHECK(found.value().lowest ==
          doctest::Approx(oligotm_of(std::string(primer), c)).epsilon(1e-9));
    const auto direct = openprimer::duplex(
        primer, openprimer::reverse_complement(primer, "primer"), c);
    REQUIRE(direct);
    CHECK(found.value().lowest == direct.value().melting);
    CHECK(found.value().enthalpy == direct.value().enthalpy);
    CHECK(found.value().entropy == direct.value().entropy);
    // 22 bases with 55 % GC melt between 55 and 70 C at these conditions
    CHECK(found.value().lowest > 55);
    CHECK(found.value().lowest < 70);
}

TEST_CASE("the temperature follows the conditions in the expected direction") {
    auto c = conditions();
    const double base = openprimer::melting(primer, c).value().lowest;
    auto more_primer = c;
    more_primer.oligo = 800;
    CHECK(openprimer::melting(primer, more_primer).value().lowest > base);
    auto less_salt = c;
    less_salt.monovalent = 10;
    less_salt.divalent = 0;
    less_salt.dntp = 0;
    CHECK(openprimer::melting(primer, less_salt).value().lowest < base);
    // the temperature of the conditions plays no role
    auto warm = c;
    warm.temperature = 340;
    CHECK(openprimer::melting(primer, warm).value().lowest == base);
}

TEST_CASE(
    "a primer longer than thal takes melts as oligotm, without energies") {
    const std::string longer(80, 'A');
    const std::string sequence = "GATTACAGCT" + longer + "CCGGTTAA";
    const auto c = conditions();
    const auto found = openprimer::melting(sequence, c);
    REQUIRE(found);
    CHECK(found.value().lowest ==
          doctest::Approx(oligotm_of(sequence, c)).epsilon(1e-9));
    CHECK(std::isnan(found.value().enthalpy));
    CHECK(std::isnan(found.value().entropy));
}

TEST_CASE("an ambiguous primer reports its lowest and highest variant") {
    const auto c = conditions();
    const auto found = openprimer::melting("GGCCTCTCCRCTTAAACCCAGG", c);
    REQUIRE(found);
    const double with_a =
        openprimer::melting("GGCCTCTCCACTTAAACCCAGG", c).value().lowest;
    const double with_g =
        openprimer::melting("GGCCTCTCCGCTTAAACCCAGG", c).value().lowest;
    CHECK(found.value().lowest == std::min(with_a, with_g));
    CHECK(found.value().highest == std::max(with_a, with_g));
    CHECK(found.value().lowest < found.value().highest);
    // the energies belong to the variant with the lowest temperature
    const auto weakest = openprimer::melting(
        with_a < with_g ? "GGCCTCTCCACTTAAACCCAGG" : "GGCCTCTCCGCTTAAACCCAGG",
        c);
    CHECK(found.value().enthalpy == weakest.value().enthalpy);
}

TEST_CASE("lower case is read, and unusable primers are reported") {
    const auto c = conditions();
    CHECK(openprimer::melting("ggcctctccacttaaacccagg", c).value().lowest ==
          openprimer::melting(primer, c).value().lowest);
    CHECK_FALSE(openprimer::melting("", c));
    // 4^6 variants are more than the limit of variants
    CHECK_FALSE(openprimer::melting("NNNNNNGGCCTCTCCACTTAAACC", c));
    CHECK_THROWS_AS(openprimer::melting("GGCCTCTCXACTTAAACC", c),
                    std::invalid_argument);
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
    for (std::size_t i = 0; i < primers.size(); ++i) {
        const auto single = openprimer::melting(primers[i], c);
        REQUIRE(found[i].has_value() == single.has_value());
        if (single) {
            CHECK(found[i].value().lowest == single.value().lowest);
            CHECK(found[i].value().highest == single.value().highest);
        }
    }
    // the same for any number of threads
    openprimer::ThreadPool one(1);
    const auto again = openprimer::melting_temperatures(primers, c, one);
    for (std::size_t i = 0; i < primers.size(); ++i) {
        CHECK(again[i].has_value() == found[i].has_value());
        if (found[i]) {
            CHECK(again[i].value().lowest == found[i].value().lowest);
        }
    }
}
