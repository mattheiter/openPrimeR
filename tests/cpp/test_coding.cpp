// The check of amino acids against a translation written out in full, on random
// sequences, and the cases that were decided.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <random>
#include <string>
#include <vector>

#include "core/coding.hpp"
#include "doctest/doctest.h"

using openprimer::Coding;
using openprimer::CodingState;
using openprimer::Match;
using openprimer::Primer;
using openprimer::Template;

namespace {

Template forward(const std::string &sequence) {
    return {sequence, "template", {0, sequence.size()}};
}

std::optional<std::uint8_t> detected(const std::string &sequence) {
    return openprimer::detect_frame(
        openprimer::base_masks(sequence, "template"));
}

// whether the primer, bound at `start` of the sequence, keeps the amino acids
bool kept(const std::string &sequence, const std::string &primer,
          std::size_t start, const Coding &coding, bool reversed = false) {
    const std::string oriented =
        reversed ? openprimer::reverse_complement(sequence, "template")
                 : sequence;
    const Template target = forward(oriented);
    const Primer bound(primer, "primer");
    Match match;
    match.start = static_cast<std::uint32_t>(start);
    for (std::size_t i = 0; i < primer.size(); ++i) {
        if ((bound.at(i) & target.at(start + i)) == 0) {
            match.mismatches |= std::uint64_t{1} << i;
        }
    }
    return openprimer::keeps_amino_acids(target, bound, match, coding,
                                         reversed);
}

const Coding in_frame{CodingState::coding, 0, 0};

// the translation of plain bases from `phase` on, whole codons only, with the
// codons before `begin` left out
std::string translation(const std::string &sequence, std::size_t begin) {
    const std::string bases = "ACGT";
    std::string result;
    for (std::size_t at = begin; at + 3 <= sequence.size(); at += 3) {
        result += openprimer::amino_acid(
            static_cast<unsigned>(bases.find(sequence[at])),
            static_cast<unsigned>(bases.find(sequence[at + 1])),
            static_cast<unsigned>(bases.find(sequence[at + 2])));
    }
    return result;
}

} // namespace

TEST_CASE("a silent mismatch keeps the amino acids and others do not") {
    // ATG GCT AAA
    const std::string sequence = "ATGGCTAAA";
    CHECK(kept(sequence, "ATGGCC", 0, in_frame));  // GCC is alanine too
    CHECK(!kept(sequence, "ATGGAT", 0, in_frame)); // aspartate
    CHECK(!kept(sequence, "GCTTAA", 3, in_frame)); // a new stop
    CHECK(kept(sequence, "GCTAAG", 3, in_frame));  // lysine
    // the codons reach beyond the primer on both sides: GCT stays alanine,
    // CAA is not the lysine AAA
    CHECK(kept(sequence, "CC", 4, in_frame));
    CHECK(!kept(sequence, "TC", 5, in_frame));
    CHECK(kept(sequence, "TC", 5, {CodingState::not_expressed, 0, 0}));
    CHECK(!kept(sequence, "ATGGCC", 0, {CodingState::unknown, 0, 0}));
    CHECK(kept(sequence, "ATGGCT", 0, {CodingState::unknown, 0, 0}));
}

TEST_CASE("mismatches before the coding start are allowed") {
    const std::string sequence = "CCCCATGGCTAAA";
    const Coding coding{CodingState::coding, 4, 1};
    CHECK(kept(sequence, "GGGGATGGCC", 0, coding));
    CHECK(!kept(sequence, "GGGGATGGAT", 0, coding));
    CHECK(!kept(sequence, "GGGGATAGCT", 0, coding));
}

TEST_CASE("a codon that reaches past the sequence could read anything there") {
    // frame 1: the first codon is ?AT, the last AA?
    const Coding coding{CodingState::coding, 0, 1};
    CHECK(!kept("ATGGCTAA", "GT", 0, coding));
    // AG? need not read what AA? does
    CHECK(!kept("ATGAA", "ATGAG", 0, in_frame));
}

TEST_CASE("ambiguity codes in templates and primers") {
    // GCN is alanine whatever N is
    CHECK(kept("GCNAAA", "GCNAAG", 0, in_frame));
    CHECK(!kept("GCN", "ACA", 0, in_frame)); // threonine
    // CTR is leucine, and so is TTA; TTC is not
    CHECK(kept("CTRAAA", "TTAAAA", 0, in_frame));
    CHECK(!kept("CTYAAA", "TTCAAA", 0, in_frame));
    // either variant of GCY is alanine like GCA
    CHECK(kept("GCA", "GCY", 0, in_frame));
    CHECK(!kept("GAA", "GAY", 0, in_frame)); // aspartate both ways
    // one of the best binding variants is enough: CAA of CAM
    CHECK(kept("CAG", "CAM", 0, in_frame));
    // where the primer matches, it has the template's base: TTG of TTR
    CHECK(kept("CTG", "TTR", 0, in_frame));
}

TEST_CASE("reverse primers write their reverse complement") {
    // forward ATG GCT AAA; on the reverse complement TTTAGCCAT
    const std::string sequence = "ATGGCTAAA";
    // at position 3 of the reverse complement, which reads AGC there
    CHECK(openprimer::reverse_complement(sequence, "t") == "TTTAGCCAT");
    CHECK(kept(sequence, "GGC", 3, in_frame, true));  // forward GCC
    CHECK(!kept(sequence, "ATC", 3, in_frame, true)); // forward GAT
}

TEST_CASE("the check agrees with translating the whole product") {
    // a fixed seed, so that a failure can be repeated
    std::mt19937_64 random(5); // NOLINT(bugprone-random-generator-seed)
    const std::string bases = "ACGT";
    std::size_t passed = 0;
    for (int round = 0; round < 20000; ++round) {
        std::string sequence(30, 'A');
        for (char &base : sequence) {
            base = bases[random() % 4];
        }
        const bool reversed = random() % 2 == 0;
        const std::string oriented =
            reversed ? openprimer::reverse_complement(sequence, "t") : sequence;
        // codons from a coding start that leaves whole codons to the end
        const std::size_t begin = 3 * (random() % 4);
        const std::size_t length = 4 + (random() % 10);
        const std::size_t start = random() % (sequence.size() - length + 1);
        std::string primer = oriented.substr(start, length);
        primer[random() % length] = bases[random() % 4];
        primer[random() % length] = bases[random() % 4];
        std::string product = oriented;
        product.replace(start, length, primer);
        if (reversed) {
            product = openprimer::reverse_complement(product, "t");
        }
        const Coding coding{CodingState::coding, begin, 0};
        const bool expected =
            translation(product, begin) == translation(sequence, begin);
        CAPTURE(round);
        CHECK(kept(sequence, primer, start, coding, reversed) == expected);
        passed += expected ? 1 : 0;
    }
    CHECK(passed > 1000);
}

TEST_CASE("a frame is detected only if it is the only one without a stop") {
    // frame 0: ATG TGA CC; frame 1: TGT GAC; frame 2: GTG ACC
    CHECK(!detected("ATGTGACC").has_value());
    // frames 1 and 2 hold TAA and TAG
    CHECK(detected("GCTAAGCTAGGC") == 0);
    // every frame has a stop
    CHECK(!detected("TAACTAGCTGAC").has_value());
    // TAR can only be a stop; TAN need not be one, which leaves two frames
    CHECK(detected("GCTARGCTAGGC") == 0);
    CHECK(!detected("GCTANGCTAGGC").has_value());
    CHECK(!detected("AC").has_value());
}

TEST_CASE("a stop codon at the end of the sequence does not hide the frame") {
    // GTG ACT AGA TAA: frame 0 with its stop codon at the end; the other
    // frames have stops inside
    CHECK(detected("GTGACTAGATAA") == std::optional<std::uint8_t>{0});
    // C CTG AGT AGA TGA: the same for frame 1
    CHECK(detected("CCTGAGTAGATGA") == std::optional<std::uint8_t>{1});
    // a stop codon inside is still a stop
    CHECK(!detected("GTGTAAAGATAA").has_value());
}
