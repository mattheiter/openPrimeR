// The binding gate: the simple structure never passes what thal does not, and
// the decisions are those of the full computation.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <string>
#include <string_view>
#include <vector>

#include "core/coverage.hpp"
#include "core/duplex_energy.hpp"
#include "core/execution.hpp"
#include "core/gate.hpp"
#include "core/matching.hpp"
#include "core/sequence.hpp"
#include "core/thermo.hpp"
#include "doctest/doctest.h"

using openprimer::base_masks;
using openprimer::ThermoConditions;

namespace {

double bound(std::string_view primer, std::string_view site,
             const ThermoConditions &conditions = {}) {
    return openprimer::bound_energy(base_masks(primer, "primer"),
                                    base_masks(site, "site"), conditions);
}

double full(std::string_view primer, std::string_view site,
            const ThermoConditions &conditions = {}) {
    return openprimer::binding_energy(base_masks(primer, "primer"),
                                      base_masks(site, "site"), conditions)
        .value_or(std::numeric_limits<double>::quiet_NaN());
}

std::string random_strand(std::mt19937_64 &random, std::size_t length,
                          std::string_view bases = "ACGT") {
    std::string result(length, 'A');
    for (char &base : result) {
        base = bases[random() % bases.size()];
    }
    return result;
}

} // namespace

TEST_CASE("a fully paired site has the energy of the bound") {
    const ThermoConditions molar{.monovalent = 1000, .divalent = 0, .dntp = 0};
    for (const std::string_view primer :
         {"CAGGTGCAGCTGGTGCAG", "GCGCGGATCCGCGC", "GGACCTGGAGGATCC"}) {
        CAPTURE(primer);
        CHECK(bound(primer, primer) ==
              doctest::Approx(full(primer, primer)).epsilon(1e-6));
        CHECK(bound(primer, primer, molar) ==
              doctest::Approx(full(primer, primer, molar)).epsilon(1e-6));
    }
    // its own reverse complement
    CHECK(bound("GACGTGCACGTC", "GACGTGCACGTC") ==
          doctest::Approx(full("GACGTGCACGTC", "GACGTGCACGTC")).epsilon(1e-6));
    CHECK(std::isinf(bound("ACACAC", "CACACA")));
    CHECK(std::isinf(bound("A", "A")));
}

TEST_CASE("a single mismatch between runs has the energy of the bound") {
    const std::string primer = "GCAGCTGGTGCAGTCTGGAG";
    for (const std::size_t at : {4U, 9U, 15U}) {
        for (const char other : {'A', 'C', 'G', 'T'}) {
            std::string site = primer;
            if (site[at] == other) {
                continue;
            }
            site[at] = other;
            CAPTURE(site);
            // thal may add the stabilization of an unpaired end
            CHECK(bound(primer, site) ==
                  doctest::Approx(full(primer, site)).epsilon(1e-6));
        }
    }
    // no loop next to a single pair
    CHECK(bound("GCAGCTGG", "GCAGATGA") ==
          doctest::Approx(bound("GCAG", "GCAG")));
}

TEST_CASE("the bound is never stronger than the structure of thal") {
    // a fixed seed, so that a failure can be repeated
    std::mt19937_64 random(21); // NOLINT(bugprone-random-generator-seed)
    const std::vector<ThermoConditions> conditions{
        {},
        {.monovalent = 1000, .divalent = 0, .dntp = 0},
        {.monovalent = 10, .divalent = 0},
        {.monovalent = 50, .divalent = 3, .dntp = 0.8}};
    std::size_t passed = 0;
    for (int round = 0; round < 4000; ++round) {
        const std::string_view bases = round % 4 == 1   ? "AT"
                                       : round % 4 == 2 ? "GC"
                                                        : "ACGT";
        std::string primer = random_strand(random, 8 + (random() % 30), bases);
        if (round % 4 == 3) {
            const std::string half = primer.substr(0, primer.size() / 2);
            primer = half + openprimer::reverse_complement(half, "half");
        }
        std::string site = primer;
        for (std::uint64_t left = random() % 7; left > 0; --left) {
            site[random() % site.size()] = "ACGT"[random() % 4];
        }
        if (round % 7 == 0) {
            site[random() % site.size()] = 'N';
            primer[random() % primer.size()] = 'S';
        }
        const ThermoConditions &used = conditions[random() % conditions.size()];
        const double found = bound(primer, site, used);
        if (found >= 0) {
            continue;
        }
        ++passed;
        CAPTURE(primer);
        CAPTURE(site);
        CHECK(found >= full(primer, site, used) - 1e-6);
    }
    CHECK(passed > 3000);
}

TEST_CASE(
    "the gate decides as the full computation, on any number of threads") {
    // a fixed seed, so that a failure can be repeated
    std::mt19937_64 random(22); // NOLINT(bugprone-random-generator-seed)
    std::vector<std::string> texts(20);
    for (std::string &text : texts) {
        text = random_strand(random, 120);
    }
    // related templates, so that sites recur
    for (std::size_t t = 10; t < texts.size(); ++t) {
        texts[t] = texts[t - 10];
        texts[t][random() % texts[t].size()] = 'A';
    }
    std::vector<openprimer::Primer> primers;
    std::vector<std::string> sequences;
    for (std::size_t p = 0; p < 12; ++p) {
        sequences.push_back(
            texts[p].substr(random() % 80, 9 + (random() % 10)));
        primers.emplace_back(sequences.back(), "primer");
    }
    std::vector<openprimer::Template> templates;
    templates.reserve(texts.size());
    for (const std::string &text : texts) {
        templates.emplace_back(text, "template",
                               openprimer::Region{0, text.size()});
    }
    const openprimer::TemplateSet set(std::move(templates));
    openprimer::SearchRules rules;
    rules.max_mismatches = 3;
    const openprimer::GateRules gate_rules;
    openprimer::ThreadPool one(1);
    const auto all =
        openprimer::find_sites(primers, set, rules, one, openprimer::Sites::all,
                               std::size_t{1} << 20U);
    std::vector<openprimer::Match> expected;
    for (const openprimer::Match &match : all) {
        const std::string &primer = sequences[match.primer];
        const std::string site =
            texts[match.template_index].substr(match.start, primer.size());
        const bool end_paired =
            (match.mismatches >> (primer.size() - 1) & 1U) == 0;
        if (end_paired && full(primer, site) <= gate_rules.max_free_energy) {
            expected.push_back(match);
        }
    }
    CHECK(!expected.empty());
    CHECK(expected.size() < all.size());
    for (const unsigned threads : {1U, 8U}) {
        openprimer::ThreadPool pool(threads);
        openprimer::BindingGate gate(primers, set, {}, gate_rules, pool.size());
        CHECK(openprimer::find_sites(
                  primers, set, rules, pool, openprimer::Sites::all,
                  std::size_t{1} << 20U, gate.filter()) == expected);
        const auto counts = gate.counts();
        CHECK(counts.three_prime + counts.bound + counts.computed +
                  counts.reused ==
              all.size());
        CHECK(counts.bound > 0);
        CHECK(counts.computed > 0);
        CHECK(counts.reused > 0);
    }
}

TEST_CASE("the energy of a site is the same when it is asked for again") {
    std::mt19937_64 random(5); // NOLINT(bugprone-random-generator-seed)
    std::string text = random_strand(random, 160);
    std::vector<std::string> texts{text, text}; // equal sites recur
    texts[1][70] = texts[1][70] == 'A' ? 'C' : 'A';
    const std::string primer_text = text.substr(50, 20);
    const std::vector<openprimer::Primer> primers{
        openprimer::Primer(primer_text, "primer")};
    std::vector<openprimer::Template> templates;
    templates.reserve(texts.size());
    for (const std::string &item : texts) {
        templates.emplace_back(item, "template",
                               openprimer::Region{0, item.size()});
    }
    const openprimer::TemplateSet set(std::move(templates));
    openprimer::SearchRules rules;
    rules.max_mismatches = 3;
    openprimer::ThreadPool pool(1);
    const auto all =
        openprimer::find_sites(primers, set, rules, pool,
                               openprimer::Sites::all, std::size_t{1} << 20U);
    CHECK(!all.empty());
    openprimer::BindingGate gate(primers, set, {}, {}, 1);
    for (const double enough : {-1000.0, 1000.0, -9.0}) {
        for (const openprimer::Match &match : all) {
            const std::string site = texts[match.template_index].substr(
                match.start, primer_text.size());
            const double simple = bound(primer_text, site);
            const double expected =
                simple <= enough ? simple : full(primer_text, site);
            const double first = gate.energy(0, match, enough);
            const double again = gate.energy(0, match, enough);
            if (std::isnan(expected)) {
                CHECK(std::isnan(first));
                CHECK(std::isnan(again));
            } else {
                CHECK(first == doctest::Approx(expected));
                CHECK(again == first);
            }
        }
    }
}

TEST_CASE("the gate judges at the temperature of its conditions, and a "
          "degenerate primer has a lower cutoff") {
    const std::string site_text = "TTTTTTCAGGTGCAGCTGGTGCAGTTTTTT";
    const std::string primer_text = "CAGGTGCAGCTGGTGCAG";
    const std::string degenerate_text = "CAGGTGCAGCTGGTGCAR"; // two variants
    std::vector<openprimer::Template> templates;
    templates.emplace_back(site_text, "template",
                           openprimer::Region{0, site_text.size()});
    const openprimer::TemplateSet set(std::move(templates));
    openprimer::SearchRules rules;
    openprimer::ThreadPool pool(1);

    ThermoConditions warm;
    warm.temperature = 331.15; // 58 C
    // the energy at the temperature of the conditions: weaker when warmer
    const double cold_energy = full(primer_text, primer_text);
    const double warm_energy = full(primer_text, primer_text, warm);
    CHECK(warm_energy > cold_energy);
    CHECK(bound(primer_text, primer_text, warm) ==
          doctest::Approx(warm_energy).epsilon(1e-6));

    const auto passes = [&](const std::string &text,
                            const ThermoConditions &conditions, double cutoff,
                            double per_variant) {
        const std::vector<openprimer::Primer> primers{
            openprimer::Primer(text, "primer")};
        const auto found =
            openprimer::find_sites(primers, set, rules, pool,
                                   openprimer::Sites::all, std::size_t{1} << 20U);
        CHECK(!found.empty());
        openprimer::GateRules gate_rules;
        gate_rules.max_free_energy = cutoff;
        gate_rules.per_variant = per_variant;
        openprimer::BindingGate gate(primers, set, conditions, gate_rules, 1);
        const double limit = gate.cutoff(0);
        return std::pair{gate.passes(0, found.front()), limit};
    };
    // between the energies at the two temperatures, only the colder passes
    const double between = (cold_energy + warm_energy) / 2;
    CHECK(passes(primer_text, {}, between, 0).first);
    CHECK(!passes(primer_text, warm, between, 0).first);
    // a degenerate primer shares the primer: its cutoff is lower by
    // per_variant * ln(2)
    const auto [ignored, limit] = passes(degenerate_text, {}, -10, 0.5);
    CHECK(limit == doctest::Approx(-10 - (0.5 * std::log(2.0))));
    CHECK(openprimer::variant_count(openprimer::Primer(degenerate_text, "p")) ==
          doctest::Approx(2.0));
    // the energy of the gate is the stronger of the two structures
    const std::vector<openprimer::BindingPair> pairs{{primer_text, primer_text}};
    openprimer::ThreadPool one(1);
    const auto energies = openprimer::gate_energies(pairs, warm, one);
    CHECK(energies[0] <= warm_energy + 1e-9);
    CHECK(energies[0] <=
          bound(primer_text, primer_text, warm) + 1e-9);
}
