// Enumeration of primer candidates against a brute-force version.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "core/candidates.hpp"
#include "core/execution.hpp"
#include "core/sequence.hpp"
#include "doctest/doctest.h"

using openprimer::CandidateSet;
using openprimer::CandidateTemplate;
using openprimer::EnumerationOptions;
using openprimer::RegionRule;

namespace {

struct Seen {
    std::size_t first_template;
    std::size_t first_position;
    std::set<std::size_t> templates;
};

// the candidates by sequence, found by looking at every window
std::map<std::string, Seen>
brute_force(const std::vector<std::string> &sequences,
            const std::vector<openprimer::Region> &regions,
            const EnumerationOptions &options) {
    std::map<std::string, Seen> found;
    for (std::size_t t = 0; t < sequences.size(); ++t) {
        const std::string &s = sequences[t];
        for (std::size_t length = options.min_length;
             length <= options.max_length; ++length) {
            for (std::size_t start = 0; start + length <= s.size(); ++start) {
                const std::size_t end = start + length;
                const bool inside =
                    options.rule == RegionRule::within
                        ? start >= regions[t].begin && end <= regions[t].end
                        : start < regions[t].end && end > regions[t].begin;
                if (!inside) {
                    continue;
                }
                std::uint64_t degeneracy = 1;
                for (std::size_t k = start; k < end; ++k) {
                    degeneracy *= static_cast<std::uint64_t>(
                        __builtin_popcount(openprimer::base_mask(s[k])));
                }
                if (degeneracy > options.max_degeneracy) {
                    continue;
                }
                auto &entry = found[s.substr(start, length)];
                if (entry.templates.empty()) {
                    entry.first_template = t;
                    entry.first_position = start;
                }
                entry.templates.insert(t);
            }
        }
    }
    return found;
}

std::string random_sequence(std::uint64_t &state, std::size_t length,
                            bool ambiguous) {
    static const char plain[] = "ACGT";
    static const char codes[] = "ACGTACGTACGTACGTRYN";
    std::string s;
    for (std::size_t i = 0; i < length; ++i) {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        const std::uint64_t r = state >> 33;
        s.push_back(ambiguous ? codes[r % (sizeof(codes) - 1)] : plain[r % 4]);
    }
    return s;
}

std::vector<CandidateTemplate>
views(const std::vector<std::string> &sequences,
      const std::vector<openprimer::Region> &regions) {
    std::vector<CandidateTemplate> result;
    result.reserve(sequences.size());
    for (std::size_t i = 0; i < sequences.size(); ++i) {
        result.push_back({sequences[i], regions[i]});
    }
    return result;
}

} // namespace

TEST_CASE("candidates equal a brute-force enumeration") {
    std::uint64_t state = 12345;
    for (const bool ambiguous : {false, true}) {
        for (const RegionRule rule :
             {RegionRule::within, RegionRule::overlap}) {
            std::vector<std::string> sequences;
            std::vector<openprimer::Region> regions;
            for (int i = 0; i < 12; ++i) {
                // a few templates share a stretch, to have repeats
                std::string s = random_sequence(state, 60, ambiguous);
                if (i % 3 == 1) {
                    s.replace(10, 30, sequences.back().substr(10, 30));
                }
                sequences.push_back(s);
                regions.push_back({static_cast<std::size_t>(5 + i),
                                   static_cast<std::size_t>(45 + i)});
            }
            EnumerationOptions options;
            options.min_length = 6;
            options.max_length = 9;
            options.rule = rule;
            options.max_degeneracy = 8;
            openprimer::ThreadPool pool(3);
            const CandidateSet set = openprimer::enumerate_candidates(
                views(sequences, regions), options, pool);
            const auto expected = brute_force(sequences, regions, options);
            REQUIRE(set.size() == expected.size());
            std::set<std::string> seen;
            for (std::size_t i = 0; i < set.size(); ++i) {
                const std::string sequence = set.sequence(i);
                REQUIRE(seen.insert(sequence).second);
                const auto found = expected.find(sequence);
                REQUIRE(found != expected.end());
                CHECK(set.first_template(i) == found->second.first_template);
                CHECK(set.first_position(i) == found->second.first_position);
                CHECK(set.template_count(i) == found->second.templates.size());
            }
            // in the order of the first occurrence
            for (std::size_t i = 1; i < set.size(); ++i) {
                CHECK(std::make_pair(set.first_template(i - 1),
                                     set.first_position(i - 1)) <=
                      std::make_pair(set.first_template(i),
                                     set.first_position(i)));
            }
        }
    }
}

TEST_CASE("the result does not depend on threads or block size") {
    std::uint64_t state = 99;
    std::vector<std::string> sequences;
    std::vector<openprimer::Region> regions;
    for (int i = 0; i < 40; ++i) {
        sequences.push_back(random_sequence(state, 120, i % 2 == 0));
        regions.push_back({10, 100});
    }
    EnumerationOptions options;
    options.min_length = 8;
    options.max_length = 12;
    options.limits.gc_ratio.min = 0.3;
    options.limits.gc_ratio.max = 0.7;
    std::vector<std::string> reference;
    for (const unsigned threads : {1u, 2u, 4u, 8u}) {
        for (const std::size_t block :
             {std::size_t{1}, std::size_t{7}, std::size_t{1000}}) {
            options.block_templates = block;
            openprimer::ThreadPool pool(threads);
            const CandidateSet set = openprimer::enumerate_candidates(
                views(sequences, regions), options, pool);
            std::vector<std::string> now;
            now.reserve(set.size());
            for (std::size_t i = 0; i < set.size(); ++i) {
                now.push_back(set.sequence(i) + ":" +
                              std::to_string(set.first_template(i)) + ":" +
                              std::to_string(set.first_position(i)) + ":" +
                              std::to_string(set.template_count(i)));
            }
            if (reference.empty()) {
                reference = now;
                REQUIRE(!reference.empty());
            } else {
                CHECK(now == reference);
            }
        }
    }
}

TEST_CASE("limits on string properties are applied to distinct candidates") {
    const std::vector<std::string> sequences = {"AAAAAAAAGCGCGCGCTTTTTTT"};
    const std::vector<openprimer::Region> regions = {{0, 23}};
    EnumerationOptions options;
    options.min_length = 8;
    options.max_length = 8;
    openprimer::ThreadPool pool(2);
    const auto all = openprimer::enumerate_candidates(views(sequences, regions),
                                                      options, pool);
    options.limits.gc_ratio.min = 0.5;
    const auto rich = openprimer::enumerate_candidates(
        views(sequences, regions), options, pool);
    CHECK(rich.size() < all.size());
    CHECK(rich.distinct() == all.size());
    for (std::size_t i = 0; i < rich.size(); ++i) {
        const std::string s = rich.sequence(i);
        const auto gc = std::count_if(
            s.begin(), s.end(), [](char c) { return c == 'G' || c == 'C'; });
        CHECK(static_cast<double>(gc) / static_cast<double>(s.size()) >= 0.5);
    }
    options.limits = {};
    options.limits.runs.max = 3;
    const auto short_runs = openprimer::enumerate_candidates(
        views(sequences, regions), options, pool);
    for (std::size_t i = 0; i < short_runs.size(); ++i) {
        const std::string s = short_runs.sequence(i);
        CHECK(s.find("AAAA") == std::string::npos);
        CHECK(s.find("TTTT") == std::string::npos);
    }
}

TEST_CASE("degeneracy limit, regions and bad input") {
    openprimer::ThreadPool pool(1);
    EnumerationOptions options;
    options.min_length = 4;
    options.max_length = 4;
    options.max_degeneracy = 4;
    // NNN has 64 variants: no window reaches it; RY in one window has 4
    const std::vector<std::string> sequences = {"ACGTNNNACRYT"};
    const std::vector<openprimer::Region> regions = {{0, 12}};
    const auto set = openprimer::enumerate_candidates(views(sequences, regions),
                                                      options, pool);
    std::set<std::string> found;
    for (std::size_t i = 0; i < set.size(); ++i) {
        found.insert(set.sequence(i));
    }
    CHECK(found.count("ACGT") == 1);
    CHECK(found.count("ACRY") == 1);
    CHECK(found.count("GTNN") == 0);
    CHECK(found.count("TNNN") == 0);
    // a region shorter than the length gives nothing; so does an empty one
    const auto none = openprimer::enumerate_candidates(
        views(sequences, {{{2, 5}}}), options, pool);
    CHECK(none.size() == 0);
    const std::vector<std::string> bad = {"ACGT-ACGT"};
    CHECK_THROWS_AS(
        openprimer::enumerate_candidates(views(bad, {{0, 9}}), options, pool),
        openprimer::InvalidSequence);
    options.min_length = 5;
    options.max_length = 4;
    CHECK_THROWS_AS(openprimer::enumerate_candidates(views(sequences, regions),
                                                     options, pool),
                    std::invalid_argument);
}
