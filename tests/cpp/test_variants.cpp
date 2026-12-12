// Conditions from PCR settings, and the expansion of ambiguity codes.

#include <algorithm>
#include <cstddef>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "core/conditions.hpp"
#include "core/sequence.hpp"
#include "core/thermo.hpp"
#include "core/variants.hpp"
#include "doctest/doctest.h"

using openprimer::base_masks;
using openprimer::PcrConditions;

namespace {

std::vector<std::string> expanded(std::string_view codes) {
    return openprimer::variants(base_masks(codes, "codes"))
        .value_or(std::vector<std::string>{});
}

std::vector<std::string> site_pairs(std::string_view primer,
                                    std::string_view site) {
    std::vector<std::string> result;
    const auto pairs = openprimer::site_variants(base_masks(primer, "primer"),
                                                 base_masks(site, "site"));
    for (const auto &pair :
         pairs.value_or(std::vector<openprimer::SiteVariant>{})) {
        result.push_back(pair.primer + "/" + pair.site);
    }
    return result;
}

// the lowest free energy of pairs of a primer and a site, in cal/mol
double strongest(const std::vector<std::string> &primers,
                 const std::vector<std::string> &sites) {
    double result = std::numeric_limits<double>::infinity();
    for (const auto &primer : primers) {
        for (const auto &site : sites) {
            const auto found = openprimer::duplex(
                primer, openprimer::reverse_complement(site, "site"));
            result = std::min(result, found ? found->free_energy : 0.0);
        }
    }
    return result;
}

} // namespace

TEST_CASE("PCR conditions become those of thal") {
    const auto defaults = openprimer::thermo_conditions({});
    CHECK(defaults.monovalent == doctest::Approx(50));
    CHECK(defaults.divalent == doctest::Approx(1.5));
    CHECK(defaults.dntp == doctest::Approx(0.8));
    CHECK(defaults.oligo == doctest::Approx(200));
    CHECK(defaults.temperature == doctest::Approx(310.15));

    const auto buffered = openprimer::thermo_conditions({.sodium = 0.01,
                                                         .magnesium = 0,
                                                         .potassium = 0.02,
                                                         .tris = 0.01,
                                                         .dntp = 0.0002,
                                                         .primer = 5e-8},
                                                        330);
    CHECK(buffered.monovalent == doctest::Approx(35));
    CHECK(buffered.divalent == 0);
    CHECK(buffered.dntp == doctest::Approx(0.2));
    CHECK(buffered.oligo == doctest::Approx(50));
    CHECK(buffered.temperature == 330);
    // magnesium alone will do
    CHECK_NOTHROW(openprimer::thermo_conditions({.potassium = 0}));
}

TEST_CASE("conditions that cannot be used are rejected") {
    const auto rejected = [](const PcrConditions &pcr, double kelvin = 310.15) {
        CHECK_THROWS_AS(openprimer::thermo_conditions(pcr, kelvin),
                        std::invalid_argument);
    };
    rejected({.sodium = -0.1});
    rejected({.magnesium = std::numeric_limits<double>::quiet_NaN()});
    rejected({.tris = std::numeric_limits<double>::infinity()});
    rejected({.template_dna = -1});
    rejected({.primer = 0});
    rejected({.magnesium = 0, .potassium = 0});
    // magnesium that the dNTPs bind entirely leaves nothing free
    rejected({.magnesium = 0.0005, .potassium = 0, .dntp = 0.0008});
    rejected({}, 0);
}

TEST_CASE("variants of a sequence") {
    CHECK(expanded("ACGT") == std::vector<std::string>{"ACGT"});
    CHECK(expanded("ARY") ==
          std::vector<std::string>{"AAC", "AAT", "AGC", "AGT"});
    CHECK(expanded("NNNNN").size() == 1024);
    CHECK(!openprimer::variants(base_masks("NNNNNR", "codes")).has_value());
    CHECK(!openprimer::variants(base_masks("RR", "codes"), 3).has_value());
}

TEST_CASE("variants of a primer on its site") {
    CHECK(site_pairs("ACRT", "ACGT") ==
          std::vector<std::string>{"ACAT/ACGT", "ACGT/ACGT"});
    CHECK(site_pairs("R", "Y") ==
          std::vector<std::string>{"A/C", "A/T", "G/C", "G/T"});
    CHECK(site_pairs("A", "N").size() == 4);
    // beyond the limit only variants that pair where the codes share bases
    CHECK(
        site_pairs("ACGTACGTACGTACGTACGT", std::string(20, 'N')) ==
        std::vector<std::string>{"ACGTACGTACGTACGTACGT/ACGTACGTACGTACGTACGT"});
    CHECK(site_pairs("ACGTAAR", "NNNNNNN") ==
          std::vector<std::string>{"ACGTAAA/ACGTAAA", "ACGTAAG/ACGTAAG"});
    CHECK(!openprimer::site_variants(base_masks("NNNNNN", "primer"),
                                     base_masks("NNNNNN", "site"))
               .has_value());
    CHECK_THROWS_AS(site_pairs("AC", "A"), std::invalid_argument);
}

TEST_CASE("listing only paired variants comes close to the strongest duplex") {
    // a fixed seed, so that a failure can be repeated
    std::mt19937_64 random(9); // NOLINT(bugprone-random-generator-seed)
    const std::string codes = "RYSWKMBDHVN";
    for (int round = 0; round < 300; ++round) {
        std::string primer(14 + (random() % 10), 'A');
        for (char &base : primer) {
            base = "ACGT"[random() % 4];
        }
        std::string site = primer;
        // up to two mismatches and one ambiguity code on either side
        site[random() % site.size()] = "ACGT"[random() % 4];
        site[random() % site.size()] = "ACGT"[random() % 4];
        primer[random() % primer.size()] = codes[random() % codes.size()];
        site[random() % site.size()] = codes[random() % codes.size()];
        CAPTURE(primer);
        CAPTURE(site);
        const auto pairs = openprimer::site_variants(
            base_masks(primer, "primer"), base_masks(site, "site"), 1);
        // a limit of 1 leaves the paired variants, if there is only one
        if (!pairs) {
            continue;
        }
        const auto &only = pairs.value_or(
            std::vector<openprimer::SiteVariant>{{primer, site}});
        const double listed = strongest({only[0].primer}, {only[0].site});
        const double all = strongest(expanded(primer), expanded(site));
        CHECK(listed >= all);
        CHECK(listed <= all + 500);
    }
}
