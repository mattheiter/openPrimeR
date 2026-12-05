#include "core/sequence.hpp"
#include "doctest/doctest.h"

#include <random>
#include <string>

using openprimer::base_mask;
using openprimer::base_symbol;
using openprimer::BaseMask;
using openprimer::InvalidSequence;
using openprimer::mirrored;
using openprimer::Primer;
using openprimer::Region;
using openprimer::reverse_complement;
using openprimer::Template;

namespace {

std::string random_sequence(std::size_t length, unsigned seed) {
    const std::string codes = "ACGTRYSWKMBDHVN";
    std::mt19937 generator(seed); // NOLINT: a fixed seed repeats the test
    std::uniform_int_distribution<std::size_t> any(0, codes.size() - 1);
    std::string result(length, 'A');
    for (char &symbol : result) {
        symbol = codes[any(generator)];
    }
    return result;
}

template <class Sequence> std::string decode(const Sequence &sequence) {
    std::string result;
    for (std::size_t i = 0; i < sequence.length(); ++i) {
        result += base_symbol(sequence.at(i));
    }
    return result;
}

} // namespace

TEST_CASE("IUPAC codes stand for their bases") {
    // A 1, C 2, G 4, T 8
    const std::pair<char, int> expected[] = {
        {'A', 1},  {'C', 2},  {'G', 4},  {'T', 8},  {'R', 5},
        {'Y', 10}, {'S', 6},  {'W', 9},  {'K', 12}, {'M', 3},
        {'B', 14}, {'D', 13}, {'H', 11}, {'V', 7},  {'N', 15}};
    for (const auto &[symbol, mask] : expected) {
        CAPTURE(symbol);
        CHECK(base_mask(symbol) == mask);
        CHECK(base_mask(static_cast<char>(symbol - 'A' + 'a')) == mask);
        CHECK(base_symbol(static_cast<BaseMask>(mask)) == symbol);
    }
    for (const char symbol : {'-', '.', '+', 'U', 'X', ' ', '1', '\0'}) {
        CAPTURE(static_cast<int>(symbol));
        CHECK(base_mask(symbol) == 0);
    }
}

TEST_CASE("primers are encoded position by position") {
    const Primer primer("acGTn", "p");
    CHECK(primer.length() == 5);
    CHECK(decode(primer) == "ACGTN");
    CHECK(primer.plane(0) == 0b10001U); // can be A: positions 0 and 4
    CHECK(primer.plane(3) == 0b11000U); // can be T: positions 3 and 4

    const std::string longest = random_sequence(64, 1);
    CHECK(decode(Primer(longest, "longest")) == longest);
}

TEST_CASE("invalid sequences are rejected with their name") {
    CHECK_THROWS_WITH_AS(Primer("ACG-T", "gapped"),
                         "sequence 'gapped': invalid symbol '-' at position 4",
                         InvalidSequence);
    CHECK_THROWS_AS(Primer("", "empty"), InvalidSequence);
    CHECK_THROWS_AS(Primer(std::string(65, 'A'), "long"), InvalidSequence);
    CHECK_THROWS_WITH_AS(Template("AC\tG", "t1", {0, 4}),
                         "sequence 't1': invalid byte 9 at position 3",
                         InvalidSequence);
    CHECK_THROWS_AS(Template("ACGT", "t2", {0, 5}), InvalidSequence);
    CHECK_THROWS_AS(Template("ACGT", "t3", {3, 2}), InvalidSequence);
    CHECK_THROWS_AS(reverse_complement("AXG", "t4"), InvalidSequence);
}

TEST_CASE("empty templates are allowed") {
    const Template empty("", "empty", {0, 0});
    CHECK(empty.length() == 0);
    CHECK(empty.window(0, 0) == 0U);
    CHECK(empty.n_count(0, 64) == 0);
    CHECK_THROWS_AS(static_cast<void>(empty.at(0)), std::out_of_range);
}

TEST_CASE("windows agree with the positions, across word borders") {
    // around the word size, and a very long sequence
    for (const std::size_t length : {1U, 63U, 64U, 65U, 128U, 1000000U}) {
        CAPTURE(length);
        const std::string sequence = random_sequence(length, 2);
        const Template encoded(sequence, "t", {0, length});
        REQUIRE(decode(encoded) == sequence);

        const std::size_t step = length > 1000 ? 997 : 1;
        for (std::size_t at = 0; at <= length; at += step) {
            std::uint64_t expected_a = 0;
            int expected_n = 0;
            for (std::size_t i = 0; i < 64 && at + i < length; ++i) {
                const char symbol = sequence[at + i];
                expected_a |= static_cast<std::uint64_t>(base_mask(symbol) & 1U)
                              << i;
                expected_n += i < 20 && symbol == 'N' ? 1 : 0;
            }
            REQUIRE(encoded.window(0, at) == expected_a);
            REQUIRE(encoded.n_count(at, 20) == expected_n);
        }
    }
}

TEST_CASE("runs of N are counted") {
    const Template encoded("ACNNNRAN", "t", {0, 8});
    CHECK(encoded.n_count(0, 8) == 4); // R is ambiguous but not N
    CHECK(encoded.n_count(2, 3) == 3);
    CHECK(encoded.n_count(5, 2) == 0);
}

TEST_CASE("the reverse orientation mirrors sequence and region") {
    CHECK(reverse_complement("AACGT", "t") == "ACGTT");
    CHECK(reverse_complement("acryswkmbdhvn", "t") == "NBDHVKMWSRYGT");

    const std::string sequence = random_sequence(500, 3);
    const std::string reversed = reverse_complement(sequence, "t");
    CHECK(reverse_complement(reversed, "t") == sequence);

    const Region region{10, 90};
    const Region other = mirrored(region, sequence.size());
    CHECK(other == Region{410, 490});
    CHECK(mirrored(other, sequence.size()) == region);
    CHECK(reverse_complement(sequence.substr(region.begin, 80), "t") ==
          reversed.substr(other.begin, 80));
    CHECK_THROWS_AS(mirrored({0, 11}, 10), InvalidSequence);
}
