// Properties of degenerate primers: the worst case over the variants, with each
// variant at its share of the concentration.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/execution.hpp"
#include "core/melting.hpp"
#include "core/property_store.hpp"
#include "core/sequence.hpp"
#include "core/thermo.hpp"
#include "core/variants.hpp"
#include "doctest/doctest.h"

using openprimer::Property;
using openprimer::PropertyStore;
using openprimer::ThermoConditions;

namespace {

ThermoConditions conditions() {
    ThermoConditions result;
    result.monovalent = 50;
    result.divalent = 1.5;
    result.dntp = 0.8;
    result.oligo = 200;
    result.temperature = 55 + 273.15;
    return result;
}

openprimer::Melting melt(const std::string &primer, const ThermoConditions &c) {
    const auto found = openprimer::melting(primer, c);
    if (!found) {
        throw std::runtime_error("no melting temperature");
    }
    return *found;
}

std::vector<std::string> expand(const std::string &primer) {
    const auto listed =
        openprimer::variants(openprimer::base_masks(primer, "primer"));
    if (!listed) {
        throw std::runtime_error("too many variants");
    }
    return *listed;
}

} // namespace

TEST_CASE("each variant melts at its share of the concentration") {
    for (const std::string primer :
         {"CAGGTGCAGCTGGTSGAGTC", "CAGGTGCARCTGGTSGAGTY",
          "CAGGTNCAGCTGGTGGAGTC"}) {
        const auto all = expand(primer);
        const double k = static_cast<double>(all.size());
        REQUIRE(all.size() > 1);
        ThermoConditions share = conditions();
        share.oligo /= k;
        double lowest = 1e9;
        double highest = -1e9;
        double undiluted = 1e9;
        for (const auto &variant : all) {
            const auto one = melt(variant, share);
            lowest = std::min(lowest, one.lowest);
            highest = std::max(highest, one.highest);
            undiluted = std::min(undiluted, melt(variant, conditions()).lowest);
        }
        const auto mixture = melt(primer, conditions());
        CHECK(mixture.lowest == doctest::Approx(lowest));
        CHECK(mixture.highest == doctest::Approx(highest));
        // dilution lowers the temperature, and not by much more than the
        // logarithm of the number of variants says
        CHECK(mixture.lowest < undiluted);
        CHECK(undiluted - mixture.lowest < 3.0 * std::log(k) + 0.5);
    }
    // a plain primer is not diluted: it is its only variant
    const auto plain = melt("CAGGTGCAGCTGGTGGAGTC", conditions());
    ThermoConditions twice = conditions();
    twice.oligo *= 2;
    CHECK(melt("CAGGTGCAGCTGGTGGAGTC", twice).lowest > plain.lowest);
}

TEST_CASE("the store holds the worst case over the variants") {
    const std::string primer = "CAGGTGCARCTGGTSGAGTY";
    const auto all = expand(primer);
    PropertyStore store({primer});
    PropertyStore variants_store(all);
    openprimer::ThreadPool pool(2);
    const ThermoConditions diluted = conditions();
    ThermoConditions share = conditions();
    share.oligo /= static_cast<double>(all.size());

    const auto low = store.values(Property::melting_lowest, diluted, pool);
    const auto high = store.values(Property::melting_highest, diluted, pool);
    const auto each_low =
        variants_store.values(Property::melting_lowest, share, pool);
    const auto each_high =
        variants_store.values(Property::melting_highest, share, pool);
    CHECK(low[0] ==
          doctest::Approx(*std::min_element(each_low.begin(), each_low.end())));
    CHECK(high[0] == doctest::Approx(*std::max_element(each_high.begin(),
                                                       each_high.end())));
    // the most stable structure of any variant
    const auto hairpin = store.values(Property::hairpin, diluted, pool);
    const auto each_hairpin =
        variants_store.values(Property::hairpin, diluted, pool);
    CHECK(hairpin[0] == doctest::Approx(*std::min_element(each_hairpin.begin(),
                                                          each_hairpin.end())));
    // the self dimer is at least as stable as that of any variant with itself
    const auto dimer = store.values(Property::self_dimer, diluted, pool);
    const auto each_dimer =
        variants_store.values(Property::self_dimer, diluted, pool);
    CHECK(dimer[0] <=
          *std::min_element(each_dimer.begin(), each_dimer.end()) + 1e-9);
    // the store agrees with the melting function
    CHECK(low[0] == doctest::Approx(melt(primer, diluted).lowest));
}
