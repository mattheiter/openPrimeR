// The store of primer properties.

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/execution.hpp"
#include "core/property_store.hpp"
#include "core/thermo.hpp"
#include "doctest/doctest.h"

using openprimer::Property;
using openprimer::PropertyStore;

namespace {

openprimer::ThermoConditions conditions(double celsius = 55,
                                        double magnesium = 1.5) {
    openprimer::ThermoConditions result;
    result.monovalent = 50;
    result.divalent = magnesium;
    result.dntp = 0.8;
    result.oligo = 200;
    result.temperature = celsius + 273.15;
    return result;
}

std::vector<std::string> primers() {
    return {"CAGGTGCAGCTGGTGGAGTC", "GGGGGCCCCCAAAAATTTTT",
            "CAGGTGCAGCTGGTGGAGTC", "ATATATATATGCGCGCGCAC"};
}

} // namespace

TEST_CASE("identical sequences share their values") {
    PropertyStore store(primers());
    CHECK(store.size() == 4);
    CHECK(store.distinct() == 3);
    openprimer::ThreadPool pool(2);
    const auto length = store.values(Property::length, conditions(), pool);
    REQUIRE(length.size() == 4);
    CHECK(length[0] == 20);
    CHECK(length[2] == length[0]);
    // three distinct sequences were computed, not four
    CHECK(store.computations(Property::length) == 3);
}

TEST_CASE("a value is computed once, whatever asks for it") {
    PropertyStore store(primers());
    openprimer::ThreadPool pool(2);
    const std::vector<std::size_t> first = {0, 1};
    const auto a =
        store.values(Property::melting_lowest, conditions(), first, pool);
    CHECK(store.computations(Property::melting_lowest) == 2);
    // the highest comes with the lowest
    CHECK(store.computations(Property::melting_highest) == 2);
    CHECK(store.computations(Property::melting_enthalpy) == 2);
    CHECK(store.computations(Property::melting_entropy) == 2);
    const auto all = store.values(Property::melting_lowest, conditions(), pool);
    // only the sequences that were not there are new
    CHECK(store.computations(Property::melting_lowest) == 3);
    CHECK(all[0] == a[0]);
    CHECK(all[1] == a[1]);
    store.values(Property::melting_lowest, conditions(), pool);
    store.values(Property::melting_highest, conditions(), pool);
    CHECK(store.computations(Property::melting_lowest) == 3);
    CHECK(store.computations(Property::melting_highest) == 3);
    // the string properties are computed together
    store.values(Property::gc_ratio, conditions(), pool);
    CHECK(store.computations(Property::runs) == 3);
    CHECK(store.computations(Property::repeats) == 3);
}

TEST_CASE("conditions have their own columns, and only if they matter") {
    PropertyStore store(primers());
    openprimer::ThreadPool pool(1);
    const auto at_55 = store.values(Property::hairpin, conditions(55), pool);
    CHECK(store.computations(Property::hairpin) == 3);
    store.values(Property::hairpin, conditions(55), pool);
    CHECK(store.computations(Property::hairpin) == 3);
    // another temperature is another value
    const auto at_37 = store.values(Property::hairpin, conditions(37), pool);
    CHECK(store.computations(Property::hairpin) == 6);
    CHECK(at_37[1] <= at_55[1]);
    // the melting temperature does not depend on the temperature of the
    // conditions, but on the salt
    store.values(Property::melting_lowest, conditions(55), pool);
    store.values(Property::melting_lowest, conditions(37), pool);
    CHECK(store.computations(Property::melting_lowest) == 3);
    store.values(Property::melting_lowest, conditions(55, 3), pool);
    CHECK(store.computations(Property::melting_lowest) == 6);
    // string properties do not depend on the conditions at all
    store.values(Property::length, conditions(55), pool);
    store.values(Property::length, conditions(37, 3), pool);
    CHECK(store.computations(Property::length) == 3);
}

TEST_CASE("values follow the order of the rows, for any number of threads") {
    std::vector<std::string> many;
    for (int i = 0; i < 300; ++i) {
        std::string s = "ACGT";
        for (int j = 0; j < 16; ++j) {
            s += "ACGT"[(i * 7 + j * j + i / 3) % 4];
        }
        many.push_back(s);
    }
    const std::vector<std::size_t> rows = {299, 0, 150, 0, 7};
    std::vector<double> reference;
    for (const unsigned threads : {1U, 2U, 4U}) {
        PropertyStore store(many);
        openprimer::ThreadPool pool(threads);
        const auto found =
            store.values(Property::self_dimer, conditions(37), rows, pool);
        REQUIRE(found.size() == rows.size());
        CHECK(found[1] == found[3]);
        if (reference.empty()) {
            reference = found;
        }
        CHECK(found == reference);
    }
}

TEST_CASE("values that do not exist are stored as missing, once") {
    PropertyStore store({std::string(70, 'A'), "CAGGTGCAGCTGGTGGAGTC"});
    openprimer::ThreadPool pool(1);
    const auto hairpin = store.values(Property::hairpin, conditions(), pool);
    CHECK(std::isnan(hairpin[0]));
    CHECK_FALSE(std::isnan(hairpin[1]));
    store.values(Property::hairpin, conditions(), pool);
    CHECK(store.computations(Property::hairpin) == 2);
}

TEST_CASE("a hairpin does not depend on the oligonucleotide concentration") {
    PropertyStore store(primers());
    openprimer::ThreadPool pool(1);
    auto diluted = conditions();
    diluted.oligo = 20;
    const auto first = store.values(Property::hairpin, conditions(), pool);
    const auto second = store.values(Property::hairpin, diluted, pool);
    CHECK(first.size() == second.size());
    for (std::size_t i = 0; i < first.size(); ++i) {
        CHECK((first[i] == second[i] ||
               (std::isnan(first[i]) && std::isnan(second[i]))));
    }
    CHECK(store.columns().size() == 1);
    // a dimer does depend on it
    store.values(Property::self_dimer, conditions(), pool);
    store.values(Property::self_dimer, diluted, pool);
    CHECK(store.columns().size() == 3);
}

TEST_CASE("bad input is reported") {
    PropertyStore store({"CAGGTGCAGCTGGTGGAGTC", "CAGXTG"});
    openprimer::ThreadPool pool(1);
    const std::vector<std::size_t> outside = {2};
    CHECK_THROWS_AS(store.values(Property::length, conditions(), outside, pool),
                    std::out_of_range);
    CHECK_THROWS_AS(store.values(Property::length, conditions(), pool),
                    std::invalid_argument);
    CHECK_THROWS_AS(openprimer::property_from_name("nothing"),
                    std::invalid_argument);
    CHECK(openprimer::property_from_name("gc_ratio") == Property::gc_ratio);
    CHECK(openprimer::property_name(Property::self_dimer) == "self_dimer");
}

TEST_CASE("memory grows with columns, not with repeated requests") {
    std::vector<std::string> many(2000, "CAGGTGCAGCTGGTGGAGTC");
    for (std::size_t i = 0; i < many.size(); ++i) {
        many[i][i % 20] = "ACGT"[(i / 20) % 4];
        many[i][(i / 7) % 20] = "ACGT"[(i / 3) % 4];
    }
    PropertyStore store(many);
    openprimer::ThreadPool pool(2);
    const std::size_t empty = store.memory();
    store.values(Property::melting_lowest, conditions(), pool);
    const std::size_t after = store.memory();
    store.values(Property::melting_lowest, conditions(), pool);
    CHECK(store.memory() == after);
    // nine bytes for each distinct sequence and column; melting fills four
    const std::size_t per_column = 9 * store.distinct();
    CHECK(after - empty <= 4 * per_column);
    CHECK(after > empty);
    const auto info = store.columns();
    CHECK(info.size() == 4);
}

TEST_CASE("sequences can be added, and what was computed stays") {
    PropertyStore store(primers());
    openprimer::ThreadPool pool(2);
    store.values(Property::melting_lowest, conditions(), pool);
    CHECK(store.computations(Property::melting_lowest) == 3);
    const auto rows = store.add({"GGGGGCCCCCAAAAATTTTT", "TTTTTTTTTTTTTTTTTTTT",
                                 "TTTTTTTTTTTTTTTTTTTT"});
    REQUIRE(rows.size() == 3);
    // a known sequence has its first row, a new one gets a row
    CHECK(rows[0] == 1);
    CHECK(rows[1] == 4);
    CHECK(rows[2] == 4);
    CHECK(store.size() == 5);
    CHECK(store.distinct() == 4);
    const auto found =
        store.values(Property::melting_lowest, conditions(), rows, pool);
    // one value is new
    CHECK(store.computations(Property::melting_lowest) == 4);
    CHECK(found[1] == found[2]);
    CHECK(store.columns().size() == 4);
}
