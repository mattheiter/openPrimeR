#ifndef OPENPRIMER_CORE_THERMO_HPP
#define OPENPRIMER_CORE_THERMO_HPP

// Free energies and melting temperatures of DNA structures, from Primer3's
// thal with its built-in nearest-neighbor parameters (src/primer3).
//
// The functions may be called from any number of threads: the parameter tables
// are set up statically and only read.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>

namespace openprimer {

// concentrations as thal takes them; the defaults are those of Primer3
struct ThermoConditions {
    double monovalent = 50;      // monovalent cations, mM
    double divalent = 1.5;       // divalent cations, mM
    double dntp = 0.6;           // dNTPs, mM
    double oligo = 50;           // oligonucleotide, nM
    double temperature = 310.15; // of the free energy, K
    // The longest loop or bulge of a duplex, in bases. thal's own limit is 30;
    // a smaller one makes the search for the best structure faster, and the
    // energy higher where the best structure has a longer loop.
    int max_loop = 30;
};

// which structures of two strands count
enum class Alignment : std::uint8_t {
    any,        // any pairing
    first_end,  // the 3' end of the first strand is paired
    second_end, // the 3' end of the second strand is paired
};

// The structure with the lowest free energy at 37 C; energies are those at the
// requested temperature.
struct Structure {
    double free_energy = 0; // cal/mol
    double enthalpy = 0;    // cal/mol
    double entropy = 0;     // cal/(mol K), with the salt correction
    double melting = 0;     // melting temperature, C
};

// the longest strand that is folded, and the longest the shorter of two may be
constexpr std::size_t max_structure_length = 60;
constexpr std::size_t max_strand_length = 10000;

struct ThermoError : std::runtime_error {
    using std::runtime_error::runtime_error;
};

// The best duplex of two strands, both given 5' to 3', or nothing if no base of
// one pairs with one of the other as required. A primer on its binding site is
// the primer and the reverse complement of the site.
//
// Strands consist of A, C, G, T and N (which pairs with nothing) in either case;
// throws std::invalid_argument
// for other symbols, bad lengths and bad conditions, ThermoError if thal fails
// and std::bad_alloc if it runs out of memory.
std::optional<Structure> duplex(std::string_view first, std::string_view second,
                                const ThermoConditions &conditions = {},
                                Alignment alignment = Alignment::any);

// the best hairpin of one strand, or nothing if it forms none
std::optional<Structure> hairpin(std::string_view strand,
                                 const ThermoConditions &conditions = {});

// A hairpin with its structure in dot-bracket notation: "(" and ")" are paired
// bases, "." unpaired ones. All dots if thal's drawing cannot be read.
struct DrawnHairpin {
    Structure structure;
    std::string pairs;
};

std::optional<DrawnHairpin>
hairpin_drawn(std::string_view strand, const ThermoConditions &conditions = {});

// A duplex of two strands with a drawing of the structure in three lines
// separated by line feeds: the first strand, bars between the paired bases and
// the second strand, aligned by spaces, 5' to 3' above and 3' to 5' below.
// Empty if the drawing cannot be read.
struct DrawnDimer {
    Structure structure;
    std::string text;
};

std::optional<DrawnDimer> duplex_drawn(std::string_view first,
                                       std::string_view second,
                                       const ThermoConditions &conditions = {});

} // namespace openprimer

#endif
