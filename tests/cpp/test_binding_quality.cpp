// The weight of a binding event by its free energy and mismatches.

#include <limits>

#include "core/binding_quality.hpp"
#include "doctest/doctest.h"

using openprimer::binding_quality;
using openprimer::QualityRules;

TEST_CASE("quality is 0 at the cutoff, 1 at saturation and linear between") {
    const QualityRules rules;
    CHECK(binding_quality(-11, 0, rules) == doctest::Approx(0));
    CHECK(binding_quality(-13, 0, rules) == doctest::Approx(0.5));
    CHECK(binding_quality(-15, 0, rules) == doctest::Approx(1));
    CHECK(binding_quality(-9, 0, rules) == 0);
}

TEST_CASE("quality does not grow beyond saturation") {
    const QualityRules rules;
    CHECK(binding_quality(-30, 0, rules) == 1);
    CHECK(binding_quality(-30, 3, rules) == doctest::Approx(0.5));
}

TEST_CASE("quality is monotone in the free energy and bounded") {
    const QualityRules rules;
    for (unsigned mismatches : {0U, 2U}) {
        double before = -1;
        for (int step = 0; step <= 84; ++step) {
            const double dg = -4 - (0.25 * step);
            const double now = binding_quality(dg, mismatches, rules);
            CHECK(now >= before);
            CHECK(now >= 0);
            CHECK(now <= 1);
            before = now;
        }
    }
}

TEST_CASE("any mismatch lowers the quality at the same energy") {
    const QualityRules rules;
    for (double dg : {-12.0, -13.5, -16.0}) {
        CHECK(binding_quality(dg, 1, rules) < binding_quality(dg, 0, rules));
        CHECK(binding_quality(dg, 1, rules) == binding_quality(dg, 4, rules));
    }
}

TEST_CASE("an unknown energy has no quality and bad rules are refused") {
    CHECK(binding_quality(std::numeric_limits<double>::quiet_NaN(), 0,
                          QualityRules{}) == 0);
    QualityRules bad;
    bad.saturation = -10;
    CHECK_THROWS_AS(bad.check(), std::invalid_argument);
    QualityRules factor;
    factor.mismatch_factor = 1.5;
    CHECK_THROWS_AS(factor.check(), std::invalid_argument);
}
