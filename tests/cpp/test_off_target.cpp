// The off-target check against sites of the reference matcher on both strands
// and products found by looking at every pair of them.

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "core/coverage.hpp"
#include "core/duplex_energy.hpp"
#include "core/matching.hpp"
#include "core/off_target.hpp"
#include "core/sequence.hpp"
#include "doctest/doctest.h"
#include "reference_matcher.hpp"

using openprimer::Match;
using openprimer::OffTargetReport;
using openprimer::OffTargetRules;
using openprimer::Primer;
using openprimer::Product;
using openprimer::Region;
using openprimer::RegionRule;
using openprimer::SearchRules;
using openprimer::Strand;
using openprimer::StrandSite;
using openprimer::Template;
using openprimer::TemplateSet;
using openprimer::ThreadPool;
using openprimer::testing::reference_matches;
using openprimer::testing::ReferenceTemplate;

namespace {

struct Case {
    std::vector<std::string> texts;
    std::vector<Strand> intended;
    std::vector<ReferenceTemplate> plus;
    std::vector<ReferenceTemplate> minus;
};

// templates with repeats of both strands of a few motifs, so that primers find
// many sites that face each other
// Varied motifs have changes in their first positions.
Case repetitive(bool varied = false) {
    // a fixed seed, so that a failure can be repeated
    std::mt19937_64 random(9); // NOLINT(bugprone-random-generator-seed)
    const auto text = [&](std::size_t length) {
        std::string result(length, 'A');
        for (char &symbol : result) {
            symbol = "ACGT"[random() % 4];
        }
        return result;
    };
    Case result;
    std::vector<std::string> motifs;
    motifs.reserve(4);
    for (int m = 0; m < 4; ++m) {
        motifs.push_back(text(12));
        result.texts.push_back(motifs.back());
        result.intended.push_back(m % 2 == 0 ? Strand::plus : Strand::minus);
    }
    for (int t = 0; t < 8; ++t) {
        std::string sequence;
        while (sequence.size() < 400) {
            std::string motif = motifs[random() % motifs.size()];
            if (varied) {
                for (std::uint64_t left = random() % 4; left > 0; --left) {
                    motif[random() % 5] = "ACGT"[random() % 4];
                }
                if (random() % 6 == 0) {
                    motif.back() = "ACGT"[random() % 4];
                }
            }
            sequence += random() % 2 == 0
                            ? motif
                            : openprimer::reverse_complement(motif, "motif");
            sequence += text(random() % 40);
        }
        const std::size_t length = sequence.size();
        const Region forward{random() % 100, 100 + (random() % 100)};
        const Region reverse{200 + (random() % 100), length - (random() % 50)};
        result.plus.push_back({sequence, forward});
        result.minus.push_back(
            {openprimer::reverse_complement(sequence, "template"),
             openprimer::mirrored(reverse, length)});
    }
    return result;
}

// the report as the definitions of the header give it, without any shortcut
OffTargetReport expected_report(const Case &data, const OffTargetRules &rules) {
    OffTargetReport report;
    bool one_direction = true;
    for (const Strand strand : data.intended) {
        one_direction = one_direction && strand == data.intended.front();
    }
    SearchRules search_rules;
    search_rules.max_mismatches =
        rules.energy ? openprimer::max_primer_length : rules.max_mismatches;
    search_rules.region = RegionRule::ignore;
    for (const Strand strand : {Strand::plus, Strand::minus}) {
        const auto &templates = strand == Strand::plus ? data.plus : data.minus;
        SearchRules inside = search_rules;
        inside.region = rules.on_target;
        const auto allowed = reference_matches(data.texts, templates, inside);
        for (const Match &match :
             reference_matches(data.texts, templates, search_rules)) {
            const std::string &primer = data.texts[match.primer];
            const std::size_t length = primer.size();
            const auto mismatches =
                static_cast<std::size_t>(std::popcount(match.mismatches));
            // whether the last `count` positions all match
            const auto matching = [&](std::size_t count) {
                return count <= length &&
                       (match.mismatches >> (length - count)) == 0;
            };
            const bool few = mismatches <= rules.max_product_mismatches;
            const bool stretch =
                rules.energy && matching(rules.energy->stretch_3prime);
            if (mismatches > rules.max_mismatches && !stretch) {
                continue;
            }
            bool binds = few;
            std::optional<double> energy;
            if (rules.energy) {
                binds = false;
                if (matching(1) && (few || stretch)) {
                    const std::string site =
                        templates[match.template_index].sequence.substr(
                            match.start, length);
                    energy = openprimer::binding_energy(
                        openprimer::base_masks(primer, "primer"),
                        openprimer::base_masks(site, "site"),
                        rules.energy->conditions);
                    binds = energy && *energy <= rules.energy->max_free_energy;
                }
            }
            const std::size_t begin =
                strand == Strand::plus
                    ? match.start
                    : templates[match.template_index].sequence.size() -
                          match.start - length;
            const bool on_target = data.intended[match.primer] == strand &&
                                   std::find(allowed.begin(), allowed.end(),
                                             match) != allowed.end();
            const bool wrong_length = one_direction &&
                                      data.intended[match.primer] == strand &&
                                      !on_target && (!rules.energy || binds);
            report.sites.push_back({match.primer, match.template_index, strand,
                                    static_cast<std::uint32_t>(begin),
                                    static_cast<std::uint32_t>(begin + length),
                                    match.mismatches, on_target, false,
                                    wrong_length, binds, energy});
        }
    }
    std::sort(
        report.sites.begin(), report.sites.end(),
        [](const StrandSite &a, const StrandSite &b) {
            return std::tie(a.template_index, a.begin, a.strand, a.primer) <
                   std::tie(b.template_index, b.begin, b.strand, b.primer);
        });
    for (std::size_t i = 0; i < report.sites.size(); ++i) {
        for (std::size_t j = 0; j < report.sites.size(); ++j) {
            StrandSite &first = report.sites[i];
            StrandSite &second = report.sites[j];
            if (first.strand != Strand::plus ||
                second.strand != Strand::minus ||
                first.template_index != second.template_index ||
                second.begin < first.end ||
                second.end - first.begin > rules.max_product_length ||
                !first.binds || !second.binds ||
                (first.on_target && second.on_target)) {
                continue;
            }
            first.in_product = true;
            second.in_product = true;
            std::optional<double> weaker;
            if (first.free_energy && second.free_energy) {
                weaker = std::max(*first.free_energy, *second.free_energy);
            }
            report.products.push_back(
                {static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(j),
                 second.end - first.begin,
                 static_cast<std::uint32_t>(std::popcount(first.mismatches) +
                                            std::popcount(second.mismatches)),
                 weaker});
        }
    }
    report.product_count = report.products.size();
    report.count_width =
        (rules.energy ? openprimer::max_primer_length : rules.max_mismatches) +
        1;
    report.counts.assign(data.texts.size() * report.count_width * 2, 0);
    for (const StrandSite &site : report.sites) {
        const auto mismatches =
            static_cast<std::size_t>(std::popcount(site.mismatches));
        ++report
              .counts[(((site.primer * report.count_width) + mismatches) * 2) +
                      (site.on_target ? 1U : 0U)];
    }
    std::sort(report.products.begin(), report.products.end(),
              [](const Product &a, const Product &b) {
                  const double first = a.free_energy.value_or(0);
                  const double second = b.free_energy.value_or(0);
                  return std::tie(first, a.mismatches, a.length, a.plus_site,
                                  a.minus_site) <
                         std::tie(second, b.mismatches, b.length, b.plus_site,
                                  b.minus_site);
              });
    if (report.products.size() > rules.max_products) {
        report.products.resize(rules.max_products);
    }
    return report;
}

TemplateSet encoded(const std::vector<ReferenceTemplate> &templates) {
    std::vector<Template> result;
    result.reserve(templates.size());
    for (const ReferenceTemplate &target : templates) {
        result.emplace_back(target.sequence, "template", target.allowed);
    }
    return TemplateSet(std::move(result));
}

OffTargetReport checked(const Case &data, const OffTargetRules &rules,
                        unsigned threads,
                        const openprimer::Control &control = {}) {
    std::vector<Primer> primers;
    primers.reserve(data.texts.size());
    for (const std::string &text : data.texts) {
        primers.emplace_back(text, "primer");
    }
    const TemplateSet plus = encoded(data.plus);
    const TemplateSet minus = encoded(data.minus);
    ThreadPool pool(threads);
    return openprimer::check_off_targets(primers, data.intended, plus, minus,
                                         rules, pool, control);
}

} // namespace

TEST_CASE("sites and products are those of the definitions") {
    const Case data = repetitive();
    for (const std::size_t mismatches : {0U, 2U}) {
        for (const std::size_t length : {30U, 120U, 100000U}) {
            for (const std::size_t listed : {7U, 100000U}) {
                OffTargetRules rules;
                rules.max_mismatches = mismatches;
                rules.max_product_length = length;
                rules.max_products = listed;
                const OffTargetReport expected = expected_report(data, rules);
                REQUIRE(expected.sites.size() > 50);
                CAPTURE(mismatches);
                CAPTURE(length);
                CAPTURE(listed);
                for (const unsigned threads : {1U, 3U}) {
                    const OffTargetReport found = checked(data, rules, threads);
                    CHECK(found.sites == expected.sites);
                    CHECK(found.products == expected.products);
                    CHECK(found.product_count == expected.product_count);
                    CHECK(found.counts == expected.counts);
                    CHECK_FALSE(found.summarized);
                }
            }
        }
    }
}

TEST_CASE("reading frames that do not belong to the templates are refused") {
    const Case data = repetitive();
    OffTargetRules rules;
    rules.coding_plus.resize(1);
    CHECK_THROWS_AS(checked(data, rules, 1), std::invalid_argument);
}

TEST_CASE("sites that need a primer outside the set are marked") {
    Case data = repetitive();
    OffTargetRules rules;
    rules.max_mismatches = 1;
    for (const Strand strand : {Strand::plus, Strand::minus}) {
        data.intended.assign(data.texts.size(), strand);
        const OffTargetReport expected = expected_report(data, rules);
        const auto marked =
            std::count_if(expected.sites.begin(), expected.sites.end(),
                          [](const StrandSite &s) { return s.wrong_length; });
        CHECK(marked > 0);
        const OffTargetReport found = checked(data, rules, 2);
        CHECK(found.sites == expected.sites);
        CHECK(found.products == expected.products);
    }
}

TEST_CASE("a site on target says whether its mismatches keep the amino acids") {
    // codons ATG GCT AAA GGT CCT GAA TTC: the third base of GCT is silent,
    // the second base of ATG is not
    const std::string sequence = "ATGGCTAAAGGTCCTGAATTCATGGCTAAAGGTCCTGAA";
    Case data;
    data.texts = {"ATGGCTAAAGGT", "ATGGCCAAAGGT", "AAGGCTAAAGGT"};
    data.intended.assign(data.texts.size(), Strand::plus);
    const Region everything{0, sequence.size()};
    data.plus.push_back({sequence, everything});
    data.minus.push_back(
        {openprimer::reverse_complement(sequence, "template"), everything});
    OffTargetRules rules;
    rules.max_mismatches = 1;
    const auto flags = [&](const OffTargetReport &report) {
        std::vector<std::pair<std::uint32_t, bool>> result;
        for (const StrandSite &site : report.sites) {
            if (site.on_target && site.begin == 0) {
                result.emplace_back(site.primer, site.keeps_amino_acids);
            }
        }
        return result;
    };
    // without a coding every site keeps them
    for (const auto &[primer, keeps] : flags(checked(data, rules, 1))) {
        CHECK(keeps);
    }
    rules.coding_plus.assign(1, {openprimer::CodingState::coding, 0, 0});
    rules.coding_minus.assign(1, {openprimer::CodingState::coding, 0, 0});
    const auto found = flags(checked(data, rules, 1));
    REQUIRE(found.size() == 3);
    CHECK(found[0] == std::make_pair(std::uint32_t{0}, true));
    CHECK(found[1] == std::make_pair(std::uint32_t{1}, true));
    CHECK(found[2] == std::make_pair(std::uint32_t{2}, false));
    // a template that is not expressed keeps everything
    rules.coding_plus.assign(1, {openprimer::CodingState::not_expressed, 0, 0});
    for (const auto &[primer, keeps] : flags(checked(data, rules, 1))) {
        CHECK(keeps);
    }
}

TEST_CASE("only sites with few mismatches make products") {
    const Case data = repetitive();
    OffTargetRules rules;
    rules.max_mismatches = 3;
    rules.max_product_mismatches = 1;
    rules.max_product_length = 200;
    const OffTargetReport expected = expected_report(data, rules);
    const OffTargetReport found = checked(data, rules, 2);
    CHECK(found.sites == expected.sites);
    CHECK(found.products == expected.products);
    CHECK(found.product_count == expected.product_count);
    CHECK(found.counts == expected.counts);
}

TEST_CASE("with energy rules sites bind by their free energy") {
    const Case data = repetitive(true);
    OffTargetRules rules;
    rules.max_mismatches = 1;
    rules.max_product_mismatches = 1;
    rules.max_product_length = 200;
    rules.energy = openprimer::EnergyRules{{}, -9, 7};
    const OffTargetReport expected = expected_report(data, rules);
    // the rules make a difference in each way
    const auto count = [&](const auto &predicate) {
        return std::count_if(expected.sites.begin(), expected.sites.end(),
                             predicate);
    };
    CHECK(count([](const StrandSite &s) {
              return s.binds && std::popcount(s.mismatches) > 1;
          }) > 0);
    CHECK(count([](const StrandSite &s) {
              return !s.binds && s.free_energy.has_value();
          }) > 0);
    CHECK(count([](const StrandSite &s) { return !s.free_energy; }) > 0);
    CHECK(expected.product_count > 0);
    for (const unsigned threads : {1U, 3U}) {
        const OffTargetReport found = checked(data, rules, threads);
        CHECK(found.sites == expected.sites);
        CHECK(found.products == expected.products);
        CHECK(found.product_count == expected.product_count);
        CHECK(found.counts == expected.counts);
    }
    // a summary keeps every candidate, so the products are the same
    OffTargetRules summary = rules;
    summary.max_mismatches = 4;
    const OffTargetReport all = checked(data, summary, 2);
    summary.max_sites = all.sites.size() - 1;
    summary.summarize = true;
    const OffTargetReport some = checked(data, summary, 2);
    CHECK(some.summarized);
    CHECK(some.sites.size() < all.sites.size());
    CHECK(some.counts == all.counts);
    CHECK(some.product_count == all.product_count);
    const auto candidates = [](const OffTargetReport &report) {
        return std::count_if(
            report.sites.begin(), report.sites.end(),
            [](const StrandSite &s) { return s.free_energy.has_value(); });
    };
    CHECK(candidates(some) == candidates(all));
}

TEST_CASE("too many sites are summarized if asked to") {
    const Case data = repetitive();
    OffTargetRules rules;
    rules.max_mismatches = 5;
    rules.max_product_mismatches = 0;
    rules.max_product_length = 200;
    const OffTargetReport all = checked(data, rules, 2);
    // the sites without mismatches and the best ones of each primer, template,
    // strand and side of the region
    std::vector<StrandSite> kept;
    for (const StrandSite &site : all.sites) {
        const auto &templates =
            site.strand == Strand::plus ? data.plus : data.minus;
        const ReferenceTemplate &target = templates[site.template_index];
        const auto inside = [&](const StrandSite &s) {
            const std::size_t length = s.end - s.begin;
            const std::size_t start =
                s.strand == Strand::plus
                    ? s.begin
                    : target.sequence.size() - s.begin - length;
            return start >= target.allowed.begin &&
                   start + length <= target.allowed.end;
        };
        // earlier in the direction of the primer wins a tie
        const auto key = [](const StrandSite &s) {
            const auto position = static_cast<std::int64_t>(s.begin);
            return std::pair(std::popcount(s.mismatches),
                             s.strand == Strand::plus ? position : -position);
        };
        const bool best = std::none_of(
            all.sites.begin(), all.sites.end(), [&](const StrandSite &other) {
                return other.primer == site.primer &&
                       other.template_index == site.template_index &&
                       other.strand == site.strand &&
                       inside(other) == inside(site) && key(other) < key(site);
            });
        if (best || site.mismatches == 0) {
            kept.push_back(site);
        }
    }
    REQUIRE(kept.size() < all.sites.size());
    rules.max_sites = all.sites.size() - 1;
    CHECK_THROWS_AS(checked(data, rules, 2), openprimer::ResultTooLarge);
    rules.summarize = true;
    for (const unsigned threads : {1U, 3U}) {
        const OffTargetReport found = checked(data, rules, threads);
        CHECK(found.summarized);
        CHECK(found.counts == all.counts);
        CHECK(found.product_count == all.product_count);
        REQUIRE(found.sites.size() == kept.size());
        for (std::size_t i = 0; i < kept.size(); ++i) {
            CHECK(found.sites[i].begin == kept[i].begin);
            CHECK(found.sites[i].primer == kept[i].primer);
            CHECK(found.sites[i].mismatches == kept[i].mismatches);
        }
    }
    rules.max_sites = 5;
    CHECK_THROWS_AS(checked(data, rules, 2), openprimer::ResultTooLarge);
}

TEST_CASE("the off-target check has limits and can be cancelled") {
    const Case data = repetitive();
    OffTargetRules rules;
    rules.max_sites = 10;
    CHECK_THROWS_AS(checked(data, rules, 2), openprimer::ResultTooLarge);
    rules.max_sites = 100000;
    openprimer::CancelToken token;
    token.cancel();
    openprimer::Control control;
    control.cancel = &token;
    CHECK_THROWS_AS(checked(data, rules, 2, control), openprimer::Cancelled);
    Case wrong = data;
    wrong.intended.pop_back();
    CHECK_THROWS_AS(checked(wrong, rules, 1), std::invalid_argument);
    wrong = data;
    wrong.minus.front().sequence += 'A';
    CHECK_THROWS_AS(checked(wrong, rules, 1), std::invalid_argument);
}
