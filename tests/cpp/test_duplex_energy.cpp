// The energies of primers on binding sites.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "core/duplex_energy.hpp"
#include "core/execution.hpp"
#include "core/sequence.hpp"
#include "core/thermo.hpp"
#include "doctest/doctest.h"

using openprimer::BindingPair;

namespace {

double energy(std::string_view primer, std::string_view site) {
    return openprimer::binding_energy(openprimer::base_masks(primer, "primer"),
                                      openprimer::base_masks(site, "site"), {})
        .value_or(std::nan(""));
}

// thal on the primer and the reverse complement of the site, in kcal/mol
double direct(std::string_view primer, std::string_view site) {
    const auto found = openprimer::duplex(
        primer, openprimer::reverse_complement(site, "site"));
    return found ? found->free_energy / 1000 : 0;
}

constexpr std::string_view primer = "CAGGTGCAGCTGGTGCAG";

} // namespace

TEST_CASE("a primer on its site is thal on the primer and the other strand") {
    CHECK(energy(primer, primer) == direct(primer, primer));
    CHECK(energy(primer, primer) < -15);
    // mismatches cost, one at the 3' end least here
    const double inner = energy(primer, "CAGGTGCAACTGGTGCAG");
    const double end = energy(primer, "CAGGTGCAGCTGGTGCAT");
    CHECK(inner == direct(primer, "CAGGTGCAACTGGTGCAG"));
    CHECK(inner > energy(primer, primer));
    CHECK(end > energy(primer, primer));
    CHECK(inner > end);
    CHECK(energy("AAAAAAAA", "TTTTTTTT") == 0);
}

TEST_CASE("the strongest variant of primer and site counts") {
    const double perfect = energy(primer, primer);
    // R is A or G; the primer and the site have A there
    CHECK(energy("CAGGTGCRGCTGGTGCAG", primer) == perfect);
    CHECK(energy(primer, "CAGGTGCRGCTGGTGCAG") == perfect);
    // Y is C or T, and neither pairs
    const double either = std::min(energy("CAGGTGCCGCTGGTGCAG", primer),
                                   energy("CAGGTGCTGCTGGTGCAG", primer));
    CHECK(energy("CAGGTGCYGCTGGTGCAG", primer) == either);
    CHECK(either > perfect);
}

TEST_CASE("pairs without an energy") {
    const std::string long_primer(61, 'A');
    CHECK(std::isnan(energy(long_primer, long_primer)));
    CHECK(std::isnan(energy("NNNNNNNNNN", "NNNNNNNNNN")));
    CHECK_THROWS_AS(energy("ACGT", "ACG"), std::invalid_argument);
}

TEST_CASE("many pairs are those of one at a time, for any number of threads") {
    // a fixed seed, so that a failure can be repeated
    std::mt19937_64 random(13); // NOLINT(bugprone-random-generator-seed)
    std::vector<std::string> sequences(40);
    for (std::string &sequence : sequences) {
        sequence.assign(18, 'A');
        for (char &base : sequence) {
            base = "ACGT"[random() % 4];
        }
    }
    sequences[0][3] = 'N';
    // many pairs occur several times
    std::vector<BindingPair> pairs;
    for (int i = 0; i < 700; ++i) {
        const std::size_t one = random() % sequences.size();
        const std::size_t two = random() % 3 == 0 ? one : random() % 8;
        pairs.push_back({sequences[one], sequences[two]});
    }
    openprimer::ThreadPool one(1);
    openprimer::ThreadPool many(8);
    const auto alone = openprimer::binding_energies(pairs, {}, one);
    CHECK(openprimer::binding_energies(pairs, {}, many) == alone);
    for (std::size_t i = 0; i < pairs.size(); i += 7) {
        CHECK(alone[i] == energy(pairs[i].primer, pairs[i].site));
    }
    pairs[5].site = "ACGT-CGTACGTACGTAC";
    CHECK_THROWS_WITH_AS(openprimer::binding_energies(pairs, {}, many),
                         doctest::Contains("site 6"),
                         openprimer::InvalidSequence);
}
