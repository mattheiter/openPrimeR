// Tiered evaluation of primers.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include "core/evaluation.hpp"
#include "core/execution.hpp"
#include "core/property_store.hpp"
#include "core/thermo.hpp"
#include "doctest/doctest.h"

using openprimer::Limit;
using openprimer::Property;
using openprimer::PropertyStore;

namespace {

openprimer::ThermoConditions conditions() {
    openprimer::ThermoConditions result;
    result.monovalent = 50;
    result.divalent = 1.5;
    result.dntp = 0.8;
    result.oligo = 200;
    result.temperature = 37 + 273.15;
    return result;
}

std::vector<std::string> many(int n) {
    std::vector<std::string> sequences;
    sequences.reserve(static_cast<std::size_t>(n));
    std::uint32_t state = 12345;
    for (int i = 0; i < n; ++i) {
        std::string s;
        for (int j = 0; j < 14 + i % 12; ++j) {
            state = state * 1664525U + 1013904223U;
            s += "ACGT"[(state >> 16) % 4];
        }
        sequences.push_back(s);
    }
    return sequences;
}

std::vector<std::size_t> all(const PropertyStore &store) {
    std::vector<std::size_t> rows(store.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        rows[i] = i;
    }
    return rows;
}

} // namespace

TEST_CASE("expensive properties are computed for the survivors only") {
    PropertyStore store(many(300));
    openprimer::ThreadPool pool(2);
    const std::vector<Limit> limits = {{Property::melting_lowest, 40, 90},
                                       {Property::length, 18, 22},
                                       {Property::self_dimer, -9, 0}};
    const auto rows = all(store);
    const auto result =
        openprimer::tiered_evaluation(store, conditions(), rows, limits, pool);
    // the length goes first, then the self dimer, then the melting temperature
    CHECK(result.evaluated[1] == 300);
    CHECK(result.evaluated[2] < 300);
    CHECK(result.evaluated[0] <= result.evaluated[2]);
    CHECK(store.computations(Property::self_dimer) == result.evaluated[2]);
    CHECK(store.computations(Property::melting_lowest) == result.evaluated[0]);
    // the primers that fail the length never meet the others
    std::size_t too_long_or_short = 0;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const double length = static_cast<double>(store.sequence(i).size());
        if (length < 18 || length > 22) {
            ++too_long_or_short;
            CHECK(result.failed[i] == 1);
        }
    }
    CHECK(too_long_or_short > 0);
    CHECK(result.evaluated[2] == 300 - too_long_or_short);
}

TEST_CASE(
    "the result does not depend on the order of the limits or on threads") {
    const std::vector<Limit> limits = {{Property::gc_ratio, 0.4, 0.6},
                                       {Property::hairpin, -2, 0},
                                       {Property::melting_lowest, 45, 70},
                                       {Property::length, 16, 24}};
    std::vector<bool> passed_reference;
    for (const unsigned threads : {1U, 3U}) {
        for (const bool reversed : {false, true}) {
            PropertyStore store(many(250));
            openprimer::ThreadPool pool(threads);
            std::vector<Limit> own = limits;
            if (reversed) {
                own.assign(limits.rbegin(), limits.rend());
            }
            const auto result = openprimer::tiered_evaluation(
                store, conditions(), all(store), own, pool);
            std::vector<bool> passed;
            passed.reserve(result.failed.size());
            for (const auto failed : result.failed) {
                passed.push_back(failed < 0);
            }
            if (passed_reference.empty()) {
                passed_reference = passed;
            }
            CHECK(passed == passed_reference);
        }
    }
    std::size_t kept = 0;
    for (const bool pass : passed_reference) {
        kept += pass ? 1 : 0;
    }
    CHECK(kept > 0);
    CHECK(kept < passed_reference.size());
}

TEST_CASE("tiered and complete evaluation agree on every value both compute") {
    PropertyStore tiered(many(200));
    PropertyStore complete(many(200));
    openprimer::ThreadPool pool(2);
    const std::vector<Limit> limits = {{Property::length, 17, 23},
                                       {Property::hairpin, -3, 0},
                                       {Property::melting_lowest, 40, 80}};
    const auto rows = all(tiered);
    const auto result =
        openprimer::tiered_evaluation(tiered, conditions(), rows, limits, pool);
    for (const Limit &limit : limits) {
        const auto lazy = tiered.values(limit.property, conditions(), pool);
        const auto full = complete.values(limit.property, conditions(), pool);
        CHECK(lazy == full);
    }
    // a primer passes if and only if all of its values are within the limits
    for (std::size_t i = 0; i < rows.size(); ++i) {
        bool within = true;
        for (const Limit &limit : limits) {
            const double v =
                complete.values(limit.property, conditions(),
                                std::vector<std::size_t>{i}, pool)[0];
            within = within && v >= limit.min && v <= limit.max;
        }
        CHECK((result.failed[i] < 0) == within);
    }
}

TEST_CASE("a primer without a value fails, and no limit passes everything") {
    PropertyStore store({std::string(70, 'A'), "CAGGTGCAGCTGGTGGAGTC"});
    openprimer::ThreadPool pool(1);
    const std::vector<Limit> limits = {{Property::hairpin, -100, 0}};
    const auto result = openprimer::tiered_evaluation(store, conditions(),
                                                      all(store), limits, pool);
    CHECK(result.failed[0] == 0);
    CHECK(result.failed[1] == -1);
    const auto none = openprimer::tiered_evaluation(store, conditions(),
                                                    all(store), {}, pool);
    CHECK(none.failed == std::vector<std::int32_t>{-1, -1});
}
