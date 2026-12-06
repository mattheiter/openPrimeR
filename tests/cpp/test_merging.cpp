// Coverage-driven merging against the matching rules of the reference matcher.

#include <cstddef>
#include <cstdint>
#include <set>
#include <string>
#include <vector>

#include "core/candidates.hpp"
#include "core/clusters.hpp"
#include "core/execution.hpp"
#include "core/merging.hpp"
#include "core/search.hpp"
#include "doctest/doctest.h"
#include "reference_matcher.hpp"

using openprimer::CandidateSet;
using openprimer::ClusterOptions;
using openprimer::ClusterSet;
using openprimer::MergeOptions;
using openprimer::SearchRules;
using openprimer::Template;
using openprimer::TemplateSet;
using openprimer::WindowIndex;

namespace {

std::uint64_t next(std::uint64_t &state) {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return state >> 33;
}

// templates sharing a site that differs at some positions
std::vector<std::string> variable_site(std::uint64_t &state,
                                       std::size_t count) {
    const std::string site = "ACGTTGCAAGCTTCGGATCC";
    std::vector<std::string> result;
    result.reserve(count);
    for (std::size_t t = 0; t < count; ++t) {
        std::string s;
        for (int i = 0; i < 12; ++i) {
            s.push_back("ACGT"[next(state) % 4]);
        }
        std::string variant = site;
        variant[3] = (t % 2 == 0) ? 'T' : 'C';
        variant[9] = (t % 3 == 0) ? 'C' : 'T';
        s += variant;
        for (int i = 0; i < 12; ++i) {
            s.push_back("ACGT"[next(state) % 4]);
        }
        result.push_back(s);
    }
    return result;
}

std::size_t reference_count(const std::string &primer,
                            const std::vector<std::string> &texts,
                            const SearchRules &rules) {
    std::vector<openprimer::testing::ReferenceTemplate> templates;
    templates.reserve(texts.size());
    for (const auto &t : texts) {
        templates.push_back({t, {0, t.size()}});
    }
    std::set<std::uint32_t> covered;
    for (const auto &m :
         openprimer::testing::reference_matches({primer}, templates, rules)) {
        covered.insert(m.template_index);
    }
    return covered.size();
}

} // namespace

TEST_CASE("merged primers cover more than their leaders and as the reference") {
    std::uint64_t state = 11;
    const auto texts = variable_site(state, 40);
    openprimer::ThreadPool pool(3);
    std::vector<openprimer::CandidateTemplate> views;
    std::vector<Template> templates;
    views.reserve(texts.size());
    templates.reserve(texts.size());
    for (const auto &t : texts) {
        views.push_back({t, {0, t.size()}});
        templates.emplace_back(t, "t", openprimer::Region{0, t.size()});
    }
    openprimer::EnumerationOptions enumeration;
    enumeration.min_length = 20;
    enumeration.max_length = 20;
    const CandidateSet windows =
        openprimer::enumerate_candidates(views, enumeration, pool);
    const WindowIndex index(windows, 20, 2, pool);
    ClusterOptions cluster_options;
    const ClusterSet clusters =
        openprimer::cluster_windows(windows, index, cluster_options, pool);
    REQUIRE(clusters.size() > 0);
    const TemplateSet set(templates, &pool);
    for (const std::size_t mismatches : {0, 1}) {
        MergeOptions options;
        options.rules.max_mismatches = mismatches;
        options.batch = 5;
        const auto merged = openprimer::merge_by_coverage(windows, clusters,
                                                          set, options, pool);
        std::size_t kept = 0;
        for (std::size_t i = 0; i < clusters.size(); ++i) {
            CHECK(merged.covered[i] ==
                  reference_count(clusters.sequence(i), texts, options.rules));
            CHECK(merged.leader_covered[i] ==
                  reference_count(windows.sequence(clusters.leader(i)), texts,
                                  options.rules));
            CHECK((merged.keep[i] != 0) ==
                  (merged.covered[i] > merged.leader_covered[i]));
            kept += merged.keep[i];
        }
        CHECK(kept == merged.kept);
        if (mismatches == 0) {
            // the site with its two variable positions: a merge covers more
            CHECK(merged.kept > 0);
        }
    }
}

TEST_CASE("the merged coverage does not depend on threads or batches") {
    std::uint64_t state = 4;
    const auto texts = variable_site(state, 70);
    openprimer::ThreadPool one(1);
    openprimer::ThreadPool four(4);
    std::vector<openprimer::CandidateTemplate> views;
    std::vector<Template> templates;
    views.reserve(texts.size());
    templates.reserve(texts.size());
    for (const auto &t : texts) {
        views.push_back({t, {0, t.size()}});
        templates.emplace_back(t, "t", openprimer::Region{0, t.size()});
    }
    openprimer::EnumerationOptions enumeration;
    enumeration.min_length = 18;
    enumeration.max_length = 18;
    const CandidateSet windows =
        openprimer::enumerate_candidates(views, enumeration, one);
    const WindowIndex index(windows, 18, 2, one);
    const ClusterSet clusters =
        openprimer::cluster_windows(windows, index, {}, one);
    const TemplateSet set_one(templates, &one);
    const TemplateSet set_four(templates, &four);
    MergeOptions a;
    MergeOptions b;
    b.batch = 3;
    const auto x =
        openprimer::merge_by_coverage(windows, clusters, set_one, a, one);
    const auto y =
        openprimer::merge_by_coverage(windows, clusters, set_four, b, four);
    CHECK(x.keep == y.keep);
    CHECK(x.covered == y.covered);
    CHECK(x.leader_covered == y.leader_covered);
    MergeOptions bad;
    bad.batch = 0;
    CHECK_THROWS_AS(
        openprimer::merge_by_coverage(windows, clusters, set_one, bad, one),
        std::invalid_argument);
}
