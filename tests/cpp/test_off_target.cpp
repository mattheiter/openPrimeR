// The off-target check against sites of the reference matcher on both strands
// and products found by looking at every pair of them.

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <random>
#include <string>
#include <tuple>
#include <vector>

#include "core/coverage.hpp"
#include "core/off_target.hpp"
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
Case repetitive() {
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
            const std::string &motif = motifs[random() % motifs.size()];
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
    search_rules.max_mismatches = rules.max_mismatches;
    search_rules.region = RegionRule::ignore;
    for (const Strand strand : {Strand::plus, Strand::minus}) {
        const auto &templates = strand == Strand::plus ? data.plus : data.minus;
        SearchRules inside = search_rules;
        inside.region = rules.on_target;
        const auto allowed = reference_matches(data.texts, templates, inside);
        for (const Match &match :
             reference_matches(data.texts, templates, search_rules)) {
            const std::size_t length = data.texts[match.primer].size();
            const std::size_t begin =
                strand == Strand::plus
                    ? match.start
                    : templates[match.template_index].sequence.size() -
                          match.start - length;
            const bool on_target = data.intended[match.primer] == strand &&
                                   std::find(allowed.begin(), allowed.end(),
                                             match) != allowed.end();
            report.sites.push_back({match.primer, match.template_index, strand,
                                    static_cast<std::uint32_t>(begin),
                                    static_cast<std::uint32_t>(begin + length),
                                    match.mismatches, on_target, false,
                                    one_direction &&
                                        data.intended[match.primer] == strand &&
                                        !on_target});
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
                (first.on_target && second.on_target)) {
                continue;
            }
            first.in_product = true;
            second.in_product = true;
            report.products.push_back(
                {static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(j),
                 second.end - first.begin,
                 static_cast<std::uint32_t>(std::popcount(first.mismatches) +
                                            std::popcount(second.mismatches))});
        }
    }
    report.product_count = report.products.size();
    std::sort(
        report.products.begin(), report.products.end(),
        [](const Product &a, const Product &b) {
            return std::tie(a.mismatches, a.length, a.plus_site, a.minus_site) <
                   std::tie(b.mismatches, b.length, b.plus_site, b.minus_site);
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
                }
            }
        }
    }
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
