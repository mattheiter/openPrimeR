// The wrapper around Primer3's thal against values printed by the unchanged
// ntthal of the vendored commit, and calls from several threads.

#include <array>
#include <cstddef>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "core/execution.hpp"
#include "core/sequence.hpp"
#include "core/thermo.hpp"
#include "doctest/doctest.h"

using openprimer::Alignment;
using openprimer::Structure;
using openprimer::ThermoConditions;

namespace {

// ntthal prints six digits
void check_values(const std::optional<Structure> &found, double entropy,
                  double enthalpy, double free_energy, double melting) {
    REQUIRE(found.has_value());
    const auto close = [](double value) {
        return doctest::Approx(value).epsilon(1e-5);
    };
    const Structure values = found.value_or(Structure{});
    CHECK(values.entropy == close(entropy));
    CHECK(values.enthalpy == close(enthalpy));
    CHECK(values.free_energy == close(free_energy));
    CHECK(values.melting == close(melting));
}

constexpr std::string_view forward = "CAGGTGCAGCTGGTGCAG";
constexpr std::string_view complement = "CTGCACCAGCTGCACCTG";

// The free energy at 37 C and 1 M sodium, in cal/mol, of a fully paired duplex
// summed from the published nearest-neighbor parameters: SantaLucia (1998),
// PNAS 95:1460, with initiation and the terminal A-T penalty of SantaLucia and
// Hicks (2004), Annu Rev Biophys 33:415. The strand starts and ends with a base
// pair and is not its own reverse complement.
double published_energy(const std::string &strand) {
    struct Step {
        std::string_view pair;
        double enthalpy; // kcal/mol
        double entropy;  // cal/(mol K)
    };
    constexpr std::array<Step, 10> steps{{{"AA", -7.9, -22.2},
                                          {"AT", -7.2, -20.4},
                                          {"TA", -7.2, -21.3},
                                          {"CA", -8.5, -22.7},
                                          {"GT", -8.4, -22.4},
                                          {"CT", -7.8, -21.0},
                                          {"GA", -8.2, -22.2},
                                          {"CG", -10.6, -27.2},
                                          {"GC", -9.8, -24.4},
                                          {"GG", -8.0, -19.9}}};
    double enthalpy = 0.2;
    double entropy = -5.7;
    for (const char end : {strand.front(), strand.back()}) {
        if (end == 'A' || end == 'T') {
            enthalpy += 2.2;
            entropy += 6.9;
        }
    }
    for (std::size_t i = 0; i + 1 < strand.size(); ++i) {
        const std::string pair = strand.substr(i, 2);
        // a step read on the other strand has the same values
        const std::string other = openprimer::reverse_complement(pair, "step");
        for (const Step &step : steps) {
            if (step.pair == pair || step.pair == other) {
                enthalpy += step.enthalpy;
                entropy += step.entropy;
                break;
            }
        }
    }
    return (1000 * enthalpy) - (310.15 * entropy);
}

const ThermoConditions molar_sodium{
    .monovalent = 1000, .divalent = 0, .dntp = 0};

} // namespace

TEST_CASE("the worked example of the published parameters") {
    // SantaLucia and Hicks (2004): CGTTGA with TCAACG, -5.35 kcal/mol; thal
    // starts a duplex with an entropy of -5.6 instead of -5.7
    const auto found = openprimer::duplex("CGTTGA", "TCAACG", molar_sodium);
    CHECK(found.value_or(Structure{}).free_energy ==
          doctest::Approx(-5350).epsilon(0.015));
}

TEST_CASE("paired duplexes have the sum of the published parameters") {
    // a fixed seed, so that a failure can be repeated
    std::mt19937_64 random(3); // NOLINT(bugprone-random-generator-seed)
    for (int round = 0; round < 200; ++round) {
        // G or C at the ends, so that no end frays
        std::string strand(12 + (random() % 18), 'A');
        for (char &base : strand) {
            base = "ACGT"[random() % 4];
        }
        strand.front() = 'G';
        strand.back() = 'C';
        const std::string other =
            openprimer::reverse_complement(strand, "strand");
        if (strand == other) {
            continue;
        }
        CAPTURE(strand);
        const auto found = openprimer::duplex(strand, other, molar_sodium);
        // 31 cal/mol from the entropy of initiation
        CHECK(found.value_or(Structure{}).free_energy ==
              doctest::Approx(published_energy(strand) - 31).epsilon(0.001));
    }
}

TEST_CASE("duplexes have the values of ntthal") {
    check_values(
        openprimer::duplex("ACGTAGCTAGCATCGATCGA", "TCGATCGATGCTAGCTACGT"),
        -437.547, -157100, -21394.6, 58.4903);
    check_values(openprimer::duplex(forward, complement), -394.916, -144200,
                 -21716.7, 61.3628);
    // one mismatch inside
    check_values(openprimer::duplex(forward, "CTGCACCAGCTACACCTG"), -342.951,
                 -123200, -16833.9, 51.8225);
    // a mismatch at the 3' end of the first strand, which has to pair
    check_values(openprimer::duplex(forward, "ATGCACCAGCTGCACCTG", {},
                                    Alignment::first_end),
                 -319.209, -112500, -13497.3, 43.4235);
    // a primer on a longer strand, in lower case
    check_values(openprimer::duplex("acgtacgtgg",
                                    "TTTTCCACGTACGTTTTTCCACGAACGTTTTTTTTTTTTT"
                                    "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"),
                 -213.091, -77200, -11109.9, 36.5799);
    // with a bulge
    check_values(openprimer::duplex("GGGGACGTAGCTAGCATCGATC",
                                    "GATCGATGCTAGCTACGGGACGTCCCC"),
                 -460.719, -163300, -20408.1, 55.5026);
}

// values of ntthal (Primer3 e23aa89) for a 24-mer in a loop, a bulge and a long
// strand; the duplex search of the vendored code must keep them
TEST_CASE("duplexes with loops and long strands have the values of ntthal") {
    constexpr std::string_view probe = "GCTAAAGACAATTACATAACATAC";
    check_values(
        openprimer::duplex(
            probe, "CTGTCTGAGACTAGAAGACATGTCTTTAGCGATGTATGTTATGTAATGATAGTGCACAC"
                   "GACCGGCG"),
        -309.054, -106100, -10247, 34.1973);
    check_values(
        openprimer::duplex(
            probe, "GTTCCATCACCCTAAGTAACCGAATAATGCGTTCGCTCTAATTGTCTTTAGCGTATGTT"
                   "ATGTTTGACTACGACGCGCTCATTCCCTTGTCGGAGAGTTATGGAACAAGGACG"),
        -292.354, -101400, -10726.5, 35.5145);
    // a second strand of 257 bases
    check_values(
        openprimer::duplex(
            probe,
            "ACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGTGTC"
            "TTTAGCGATGTATGTTATGTAATCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACTGGCA"
            "TTTTTATTACACTCAGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGCGCGCCCTC"
            "CTGAAGTGCGTGGACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAACTCCAGCGCGG"
            "TCA"),
        -310.254, -106400, -10174.9, 33.9987);
}

TEST_CASE("a shorter longest loop raises the energy of long loops only") {
    // two halves of a GC-rich primer that pair with a site holding 12 more
    // bases between them: a bulge of 12 bases
    constexpr std::string_view primer = "GCCGCGGCGCGCGCCGCGGCGCCG";
    const std::string site =
        std::string("GCGCGCCGCGGC") + "ATATTATAATTA" + "CGGCGCCGCGGC";
    const auto energy = [&](int longest) {
        openprimer::ThermoConditions conditions;
        conditions.max_loop = longest;
        const auto found = openprimer::duplex(primer, site, conditions);
        REQUIRE(found.has_value());
        return found.value_or(Structure{}).free_energy;
    };
    CHECK(energy(30) == doctest::Approx(-25818.667578).epsilon(1e-6));
    CHECK(energy(8) == doctest::Approx(-20166.903518).epsilon(1e-6));
    // a loop that fits is unaffected
    CHECK(energy(16) == doctest::Approx(energy(30)).epsilon(1e-9));
    openprimer::ThermoConditions bad;
    bad.max_loop = 1;
    CHECK_THROWS_AS(openprimer::duplex(primer, site, bad),
                    std::invalid_argument);
    bad.max_loop = 31;
    CHECK_THROWS_AS(openprimer::duplex(primer, site, bad),
                    std::invalid_argument);
}

TEST_CASE("salt, concentrations and temperature are passed on") {
    check_values(
        openprimer::duplex(
            forward, complement,
            {.monovalent = 100, .divalent = 0, .dntp = 0, .oligo = 250}),
        -398.005, -144200, -20758.8, 61.4475);
    check_values(openprimer::duplex(forward, complement,
                                    {.monovalent = 50,
                                     .divalent = 3,
                                     .dntp = 0.2,
                                     .temperature = 333.15}),
                 -392.253, -144200, -13521, 63.4425);
}

TEST_CASE("the end that has to pair can be that of either strand") {
    const std::string leader = "ATGGACTGGACCTGGAG";
    check_values(openprimer::duplex(leader, leader, {}, Alignment::first_end),
                 -144.018, -45700, -1032.73, -19.5102);
    check_values(openprimer::duplex(leader, "CCTCCAGAGGTTTCCAT", {},
                                    Alignment::second_end),
                 -242.684, -80100, -4831.6, 14.1091);
}

TEST_CASE("the drawing of a hairpin gives its pairs, also with loops") {
    std::mt19937 random(5); // NOLINT(bugprone-random-generator-seed)
    int with_loops = 0;
    for (int k = 0; k < 1500; ++k) {
        std::string strand(20 + (random() % 30), 'A');
        for (char &base : strand) {
            base = "ACGT"[random() % 4];
        }
        const auto drawn = openprimer::hairpin_drawn(strand, {});
        if (!drawn) {
            continue;
        }
        INFO(strand);
        const std::string &pairs = drawn->pairs;
        REQUIRE(pairs.size() == strand.size());
        // balanced, and every pair is a Watson-Crick pair
        std::vector<std::size_t> open;
        for (std::size_t i = 0; i < pairs.size(); ++i) {
            if (pairs[i] == '(') {
                open.push_back(i);
            } else if (pairs[i] == ')') {
                REQUIRE_FALSE(open.empty());
                const char a = strand[open.back()];
                const char b = strand[i];
                CHECK(((a == 'A' && b == 'T') || (a == 'T' && b == 'A') ||
                       (a == 'C' && b == 'G') || (a == 'G' && b == 'C')));
                open.pop_back();
            }
        }
        CHECK(open.empty());
        CHECK(pairs.find('(') != std::string::npos);
        // a stem that is broken by a loop on one or both sides
        std::size_t stems = 0;
        for (std::size_t i = 0; i < pairs.size(); ++i) {
            if (pairs[i] == '(' && (i == 0 || pairs[i - 1] != '(')) {
                ++stems;
            }
        }
        with_loops += stems > 1 ? 1 : 0;
    }
    CHECK(with_loops > 0);
}

TEST_CASE("hairpins have the values of ntthal") {
    check_values(openprimer::hairpin("GGGGCCCCAAAAGGGGCCCC"), -171.73, -61600,
                 -8338.06, 85.5534);
    check_values(openprimer::hairpin("CCGCAGTAAGCTGCGG"), -145.908, -50600,
                 -5346.54, 73.6432);
    check_values(
        openprimer::hairpin("CCGCAGTAAGCTGCGG", {.monovalent = 50,
                                                 .divalent = 0,
                                                 .dntp = 0.8,
                                                 .temperature = 328.15}),
        -148.092, -50600, -2003.56, 68.5292);
}

TEST_CASE("strands that cannot pair have no structure") {
    CHECK(!openprimer::duplex("AAAAAAAA", "AAAAAAAA").has_value());
    CHECK(!openprimer::duplex("AAAAAAAA", "CCCCCCCC", {}, Alignment::first_end)
               .has_value());
    CHECK(!openprimer::hairpin("AAAAAAAAAAAA").has_value());
}

TEST_CASE("bad strands and conditions are rejected") {
    const std::string long_strand(61, 'A');
    CHECK_THROWS_AS(openprimer::duplex("", "ACGT"), std::invalid_argument);
    CHECK_THROWS_AS(openprimer::duplex("ACGR", "ACGT"), std::invalid_argument);
    // N, a base that pairs with nothing, is taken (the N of a 5' tail)
    CHECK_NOTHROW(openprimer::duplex("ACGN", "ACGT"));
    CHECK_THROWS_AS(openprimer::duplex(std::string("AC\0GT", 5), "ACGT"),
                    std::invalid_argument);
    CHECK_THROWS_AS(openprimer::duplex(long_strand, long_strand),
                    std::invalid_argument);
    CHECK_NOTHROW(openprimer::duplex(long_strand, "TTTT"));
    CHECK_THROWS_AS(openprimer::duplex(std::string(10001, 'A'), "TTTT"),
                    std::invalid_argument);
    CHECK_THROWS_AS(openprimer::hairpin(long_strand), std::invalid_argument);
    CHECK_THROWS_AS(openprimer::duplex("ACGT", "ACGT", {.oligo = 0}),
                    std::invalid_argument);
    CHECK_THROWS_AS(openprimer::duplex("ACGT", "ACGT", {.divalent = -1}),
                    std::invalid_argument);
    CHECK_THROWS_AS(
        openprimer::duplex("ACGT", "ACGT",
                           {.monovalent = 0, .divalent = 0.5, .dntp = 0.5}),
        std::invalid_argument);
}

TEST_CASE("calls from several threads give the results of one") {
    // a fixed seed, so that a failure can be repeated
    std::mt19937_64 random(7); // NOLINT(bugprone-random-generator-seed)
    const auto strand = [&] {
        std::string result(15 + (random() % 20), 'A');
        for (char &base : result) {
            base = "ACGT"[random() % 4];
        }
        return result;
    };
    std::vector<std::pair<std::string, std::string>> pairs(600);
    for (auto &pair : pairs) {
        pair = {strand(), strand()};
    }
    // a duplex of two strands and a hairpin of the first, as free energies
    const auto energies = [&](unsigned threads) {
        std::vector<double> result(2 * pairs.size(), 0);
        openprimer::ThreadPool pool(threads);
        pool.parallel_for(pairs.size(), 1, [&](const openprimer::Chunk &chunk) {
            for (std::size_t i = chunk.begin; i < chunk.end; ++i) {
                const auto two =
                    openprimer::duplex(pairs[i].first, pairs[i].second);
                const auto one = openprimer::hairpin(pairs[i].first);
                result[2 * i] = two ? two->free_energy : 0;
                result[(2 * i) + 1] = one ? one->free_energy : 0;
            }
        });
        return result;
    };
    CHECK(energies(8) == energies(1));
}
