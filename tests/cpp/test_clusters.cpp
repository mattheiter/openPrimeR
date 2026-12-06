// Clusters of windows and their consensus against a plain version.

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/candidates.hpp"
#include "core/clusters.hpp"
#include "core/execution.hpp"
#include "core/sequence.hpp"
#include "core/window_index.hpp"
#include "doctest/doctest.h"

using openprimer::CandidateSet;
using openprimer::ClusterOptions;
using openprimer::ClusterSet;
using openprimer::WindowIndex;

namespace {

std::uint64_t next(std::uint64_t &state) {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return state >> 33;
}

// templates that are mutated copies of a few bases, so that windows cluster
std::vector<std::string> related(std::uint64_t &state, std::size_t count,
                                 bool ambiguous) {
    std::vector<std::string> bases;
    for (int b = 0; b < 3; ++b) {
        std::string s;
        for (int i = 0; i < 70; ++i) {
            s.push_back("ACGT"[next(state) % 4]);
        }
        bases.push_back(s);
    }
    std::vector<std::string> result;
    result.reserve(count);
    for (std::size_t t = 0; t < count; ++t) {
        std::string s = bases[t % 3];
        for (int c = 0; c < 4; ++c) {
            s[next(state) % s.size()] = "ACGT"[next(state) % 4];
        }
        if (ambiguous && t % 5 == 0) {
            s[next(state) % s.size()] = 'R';
        }
        result.push_back(s);
    }
    return result;
}

CandidateSet windows_of(const std::vector<std::string> &sequences,
                        std::size_t length, openprimer::ThreadPool &pool) {
    std::vector<openprimer::CandidateTemplate> templates;
    templates.reserve(sequences.size());
    for (const auto &s : sequences) {
        templates.push_back({s, {0, s.size()}});
    }
    openprimer::EnumerationOptions options;
    options.min_length = length;
    options.max_length = length;
    return openprimer::enumerate_candidates(templates, options, pool);
}

std::size_t mismatches(const CandidateSet &set, std::size_t a, std::size_t b,
                       std::size_t length) {
    std::size_t wrong = 0;
    for (std::size_t i = 0; i < length; ++i) {
        wrong += (set.masks(a)[i] & set.masks(b)[i]) == 0 ? 1 : 0;
    }
    return wrong;
}

struct Expected {
    std::uint32_t leader;
    std::uint32_t members;
    std::uint64_t weight;
    std::string sequence;
};

// leader clustering by looking at every pair; the consensus keeps every base
// of any member
std::vector<Expected> plain(const CandidateSet &set, std::size_t length,
                            std::size_t d, std::size_t &clusters) {
    std::vector<std::uint32_t> order;
    order.reserve(set.size());
    for (std::size_t i = 0; i < set.size(); ++i) {
        order.push_back(static_cast<std::uint32_t>(i));
    }
    std::sort(order.begin(), order.end(),
              [&](std::uint32_t a, std::uint32_t b) {
                  return set.template_count(a) != set.template_count(b)
                             ? set.template_count(a) > set.template_count(b)
                             : a < b;
              });
    std::vector<bool> taken(set.size(), false);
    std::vector<Expected> result;
    std::set<std::string> seen;
    clusters = 0;
    for (const std::uint32_t leader : order) {
        if (taken[leader]) {
            continue;
        }
        ++clusters;
        std::vector<std::uint32_t> members{leader};
        taken[leader] = true;
        for (std::size_t j = 0; j < set.size(); ++j) {
            if (!taken[j] && mismatches(set, leader, j, length) <= d) {
                taken[j] = true;
                members.push_back(static_cast<std::uint32_t>(j));
            }
        }
        if (members.size() < 2) {
            continue;
        }
        std::vector<openprimer::BaseMask> united(length, 0);
        std::uint64_t weight = 0;
        for (const std::uint32_t m : members) {
            weight += set.template_count(m);
            for (std::size_t i = 0; i < length; ++i) {
                united[i] = static_cast<openprimer::BaseMask>(united[i] |
                                                              set.masks(m)[i]);
            }
        }
        std::string text;
        for (const auto mask : united) {
            text.push_back(openprimer::base_symbol(mask));
        }
        if (seen.insert(text).second) {
            result.push_back({leader,
                              static_cast<std::uint32_t>(members.size()),
                              weight, text});
        }
    }
    return result;
}

ClusterOptions all_bases(std::size_t d) {
    ClusterOptions options;
    options.max_mismatches = d;
    options.min_base_share = 0;
    options.single_3prime = 0;
    options.max_degeneracy = std::uint64_t{1} << 40;
    return options;
}

} // namespace

TEST_CASE("clusters equal a plain leader clustering") {
    std::uint64_t state = 31;
    for (const bool ambiguous : {false, true}) {
        const auto sequences = related(state, 24, ambiguous);
        openprimer::ThreadPool pool(3);
        const CandidateSet set = windows_of(sequences, 16, pool);
        for (const std::size_t d : {0, 1, 2}) {
            const WindowIndex index(set, 16, 2, pool);
            for (const std::size_t batch : {1, 7, 256}) {
                ClusterOptions options = all_bases(d);
                options.batch = batch;
                const ClusterSet got =
                    openprimer::cluster_windows(set, index, options, pool);
                std::size_t clusters = 0;
                const auto expected = plain(set, 16, d, clusters);
                CHECK(got.clusters() == clusters);
                REQUIRE(got.size() == expected.size());
                for (std::size_t i = 0; i < got.size(); ++i) {
                    CHECK(got.leader(i) == expected[i].leader);
                    CHECK(got.members(i) == expected[i].members);
                    CHECK(got.weight(i) == expected[i].weight);
                    CHECK(got.sequence(i) == expected[i].sequence);
                }
            }
        }
    }
}

TEST_CASE("the consensus respects the share and the degeneracy") {
    std::uint64_t state = 5;
    const auto sequences = related(state, 30, false);
    openprimer::ThreadPool pool(2);
    const CandidateSet set = windows_of(sequences, 18, pool);
    const WindowIndex index(set, 18, 2, pool);
    for (const std::uint64_t limit : {1, 2, 4, 16}) {
        ClusterOptions options;
        options.max_degeneracy = limit;
        options.min_base_share = 0.05;
        const ClusterSet got =
            openprimer::cluster_windows(set, index, options, pool);
        CHECK(got.size() > 0);
        for (std::size_t i = 0; i < got.size(); ++i) {
            std::uint64_t product = 1;
            for (std::size_t k = 0; k < 18; ++k) {
                REQUIRE(got.masks(i)[k] != 0);
                product *=
                    static_cast<std::uint64_t>(std::popcount(got.masks(i)[k]));
            }
            CHECK(product <= limit);
        }
    }
    // a share of 1 leaves one base per position: no degeneracy
    ClusterOptions single;
    single.min_base_share = 1;
    const ClusterSet got =
        openprimer::cluster_windows(set, index, single, pool);
    for (std::size_t i = 0; i < got.size(); ++i) {
        for (std::size_t k = 0; k < 18; ++k) {
            CHECK(std::popcount(got.masks(i)[k]) == 1);
        }
    }
}

TEST_CASE("the clusters do not depend on the number of threads") {
    std::uint64_t state = 77;
    const auto sequences = related(state, 40, true);
    openprimer::ThreadPool one(1);
    openprimer::ThreadPool four(4);
    const CandidateSet set_one = windows_of(sequences, 20, one);
    const CandidateSet set_four = windows_of(sequences, 20, four);
    const WindowIndex index_one(set_one, 20, 2, one);
    const WindowIndex index_four(set_four, 20, 2, four);
    ClusterOptions a;
    ClusterOptions b;
    b.batch = 3;
    const ClusterSet x =
        openprimer::cluster_windows(set_one, index_one, a, one);
    const ClusterSet y =
        openprimer::cluster_windows(set_four, index_four, b, four);
    REQUIRE(x.size() == y.size());
    CHECK(x.clusters() == y.clusters());
    for (std::size_t i = 0; i < x.size(); ++i) {
        CHECK(x.sequence(i) == y.sequence(i));
        CHECK(x.leader(i) == y.leader(i));
        CHECK(x.weight(i) == y.weight(i));
    }
}

TEST_CASE("clustering rejects bad arguments") {
    openprimer::ThreadPool pool(1);
    const CandidateSet set = windows_of({"ACGTACGTACGTACGTACGTAC"}, 18, pool);
    const WindowIndex index(set, 18, 1, pool);
    ClusterOptions options;
    options.max_mismatches = 2;
    CHECK_THROWS_AS(openprimer::cluster_windows(set, index, options, pool),
                    std::invalid_argument);
    options.max_mismatches = 1;
    options.min_base_share = 1.5;
    CHECK_THROWS_AS(openprimer::cluster_windows(set, index, options, pool),
                    std::invalid_argument);
    options.min_base_share = 0.1;
    options.max_degeneracy = 0;
    CHECK_THROWS_AS(openprimer::cluster_windows(set, index, options, pool),
                    std::invalid_argument);
}

TEST_CASE("the 3' end stays unambiguous and added variants are counted") {
    // two windows that differ at position 2 and at the last one
    openprimer::ThreadPool pool(1);
    const CandidateSet set =
        windows_of({"ACGTACGTACGTACGTAA", "ACCTACGTACGTACGTAG"}, 18, pool);
    REQUIRE(set.size() == 2);
    const WindowIndex index(set, 18, 2, pool);
    ClusterOptions options;
    options.min_base_share = 0.1;
    const ClusterSet kept =
        openprimer::cluster_windows(set, index, options, pool);
    REQUIRE(kept.size() == 1);
    // the last base is one of the two, position 2 is S; the merge adds the
    // variant that has the other last base
    CHECK(kept.sequence(0).substr(0, 17) == "ACSTACGTACGTACGTA");
    CHECK(std::popcount(kept.masks(0)[17]) == 1);
    CHECK(kept.added_variants(0) == 1);
    options.single_3prime = 0;
    const ClusterSet open =
        openprimer::cluster_windows(set, index, options, pool);
    CHECK(open.sequence(0) == "ACSTACGTACGTACGTAR");
    CHECK(open.added_variants(0) == 2);
}
