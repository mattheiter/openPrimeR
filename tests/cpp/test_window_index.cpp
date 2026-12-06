// The window index against a comparison of every window.

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/candidates.hpp"
#include "core/execution.hpp"
#include "core/sequence.hpp"
#include "core/window_index.hpp"
#include "doctest/doctest.h"

using openprimer::BaseMask;
using openprimer::CandidateSet;
using openprimer::CandidateTemplate;
using openprimer::EnumerationOptions;
using openprimer::WindowIndex;

namespace {

std::uint64_t next(std::uint64_t &state) {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return state >> 33;
}

std::string random_sequence(std::uint64_t &state, std::size_t length,
                            bool ambiguous) {
    static const char codes[] = "ACGTACGTACGTACGTRYN";
    std::string s;
    for (std::size_t i = 0; i < length; ++i) {
        s.push_back(ambiguous ? codes[next(state) % (sizeof(codes) - 1)]
                              : "ACGT"[next(state) % 4]);
    }
    return s;
}

// a copy with `changes` positions replaced
std::string mutate(std::uint64_t &state, std::string s, std::size_t changes) {
    for (std::size_t i = 0; i < changes; ++i) {
        s[next(state) % s.size()] = "ACGT"[next(state) % 4];
    }
    return s;
}

CandidateSet windows_of(const std::vector<std::string> &sequences,
                        std::size_t min_length, std::size_t max_length,
                        std::uint64_t max_degeneracy,
                        openprimer::ThreadPool &pool) {
    std::vector<CandidateTemplate> templates;
    templates.reserve(sequences.size());
    for (const auto &s : sequences) {
        templates.push_back({s, {0, s.size()}});
    }
    EnumerationOptions options;
    options.min_length = min_length;
    options.max_length = max_length;
    options.max_degeneracy = max_degeneracy;
    return openprimer::enumerate_candidates(templates, options, pool);
}

std::vector<std::uint32_t> brute(const CandidateSet &set, std::size_t length,
                                 const std::vector<BaseMask> &query,
                                 std::size_t mismatches) {
    std::vector<std::uint32_t> result;
    for (std::size_t i = 0; i < set.size(); ++i) {
        if (set.length(i) != length) {
            continue;
        }
        std::size_t wrong = 0;
        for (std::size_t p = 0; p < length; ++p) {
            wrong += (set.masks(i)[p] & query[p]) == 0 ? 1 : 0;
        }
        if (wrong <= mismatches) {
            result.push_back(static_cast<std::uint32_t>(i));
        }
    }
    return result;
}

} // namespace

TEST_CASE("the window index finds what a comparison of every window finds") {
    std::uint64_t state = 99;
    for (const bool ambiguous : {false, true}) {
        // related templates, so that near windows exist
        std::vector<std::string> sequences;
        sequences.reserve(20);
        const std::string base = random_sequence(state, 80, false);
        for (int i = 0; i < 20; ++i) {
            sequences.push_back(i % 4 == 3
                                    ? random_sequence(state, 80, ambiguous)
                                    : mutate(state, base, 4));
        }
        openprimer::ThreadPool pool(3);
        const CandidateSet set = windows_of(sequences, 14, 16, 16, pool);
        for (const std::size_t length : {14, 15, 16}) {
            for (const std::size_t k : {0, 1, 2, 3}) {
                const WindowIndex index(set, length, k, pool);
                CHECK(index.size() > 0);
                std::vector<std::uint32_t> found;
                for (int q = 0; q < 25; ++q) {
                    // queries: a window of a template with changes, or an
                    // ambiguous sequence
                    std::string text = mutate(
                        state, base.substr(next(state) % 50, length), q % 4);
                    if (q % 5 == 4) {
                        text[next(state) % length] = 'R';
                        text[next(state) % length] = 'N';
                    }
                    const auto query = openprimer::base_masks(text, "query");
                    for (std::size_t d = 0; d <= k; ++d) {
                        index.find(query.data(), d, found);
                        CHECK(found == brute(set, length, query, d));
                    }
                }
            }
        }
    }
}

TEST_CASE("windows with too many variants are found as well") {
    std::vector<std::string> sequences = {
        "ACGTACGTACGTACGTAC", "ACGTACGTACGTACGTAT", "NNNNNNNACGTACGTACG"};
    openprimer::ThreadPool pool(2);
    const CandidateSet set = windows_of(sequences, 18, 18, 1U << 20, pool);
    REQUIRE(set.size() == 3);
    const WindowIndex index(set, 18, 0, pool);
    // 7 N in one segment: 4^7 variants, more than the limit
    const auto query = openprimer::base_masks("TTTTTTTACGTACGTACG", "query");
    std::vector<std::uint32_t> found;
    index.find(query.data(), 0, found);
    CHECK(found == brute(set, 18, query, 0));
    CHECK(found.size() == 1);
}

TEST_CASE("the window index does not depend on the number of threads") {
    std::uint64_t state = 7;
    std::vector<std::string> sequences;
    sequences.reserve(30);
    for (int i = 0; i < 30; ++i) {
        sequences.push_back(random_sequence(state, 100, i % 2 == 0));
    }
    openprimer::ThreadPool one(1);
    openprimer::ThreadPool four(4);
    const CandidateSet set_one = windows_of(sequences, 18, 20, 16, one);
    const CandidateSet set_four = windows_of(sequences, 18, 20, 16, four);
    const WindowIndex a(set_one, 19, 2, one);
    const WindowIndex b(set_four, 19, 2, four);
    CHECK(a.size() == b.size());
    CHECK(a.memory() == b.memory());
    std::vector<std::uint32_t> found_a;
    std::vector<std::uint32_t> found_b;
    for (int q = 0; q < 15; ++q) {
        const auto query = openprimer::base_masks(
            mutate(state, sequences[2 * q + 1].substr(5, 19), 2), "query");
        a.find(query.data(), 2, found_a);
        b.find(query.data(), 2, found_b);
        CHECK(found_a == found_b);
        CHECK(!found_a.empty());
    }
}

TEST_CASE("the window index rejects bad arguments") {
    openprimer::ThreadPool pool(1);
    const CandidateSet set =
        windows_of({"ACGTACGTACGTACGTACGTAC"}, 18, 18, 16, pool);
    CHECK_THROWS_AS(WindowIndex(set, 0, 1, pool), std::invalid_argument);
    CHECK_THROWS_AS(WindowIndex(set, 65, 1, pool), std::invalid_argument);
    CHECK_THROWS_AS(WindowIndex(set, 2, 2, pool), std::invalid_argument);
    CHECK_THROWS_AS(WindowIndex(set, 64, 0, pool), std::invalid_argument);
    const WindowIndex index(set, 18, 1, pool);
    const auto query = openprimer::base_masks("ACGTACGTACGTACGTAC", "query");
    std::vector<std::uint32_t> found;
    CHECK_THROWS_AS(index.find(query.data(), 2, found), std::invalid_argument);
    const auto wide = openprimer::base_masks("NNNNNNNNNNNNNNNNNN", "query");
    CHECK_THROWS_AS(index.find(wide.data(), 1, found), std::invalid_argument);
    // no windows of another length
    const WindowIndex other(set, 20, 1, pool);
    CHECK(other.size() == 0);
}
