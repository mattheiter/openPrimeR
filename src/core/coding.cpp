#include "core/coding.hpp"

#include <array>
#include <bit>
#include <string_view>

namespace openprimer {

namespace {

// in the order AAA, AAC, AAG, AAT, ACA, ...
constexpr std::string_view genetic_code =
    "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";

using Codon = std::array<BaseMask, 3>;

// calls use(amino acid) for everything the three codes can read, until it
// returns false; returns whether it never did
template <class Use> bool for_all_readings(const Codon &codes, Use use) {
    for (unsigned a = 0; a < base_count; ++a) {
        for (unsigned b = 0; b < base_count; ++b) {
            for (unsigned c = 0; c < base_count; ++c) {
                if (((codes[0] >> a) & (codes[1] >> b) & (codes[2] >> c) &
                     1U) != 0 &&
                    !use(a, b, c)) {
                    return false;
                }
            }
        }
    }
    return true;
}

BaseMask complement(BaseMask mask) noexcept {
    // A and T, C and G: the order of the bits reversed
    return static_cast<BaseMask>(((mask & 1U) << 3U) | ((mask & 2U) << 1U) |
                                 ((mask & 4U) >> 1U) | ((mask & 8U) >> 3U));
}

// Whether some choice of the primer's bases keeps the amino acid for every base
// the template may have. `product` holds, where the primer covers the codon,
// the bases its best binding variants can have there.
bool codon_kept(const Codon &template_codes, const Codon &product,
                const std::array<bool, 3> &covered) {
    // positions the primer does not cover follow the template
    Codon choices{};
    for (std::size_t i = 0; i < 3; ++i) {
        choices[i] = covered[i] ? product[i] : BaseMask{1};
    }
    return !for_all_readings(choices, [&](unsigned a, unsigned b, unsigned c) {
        // false stops the loop: this choice always keeps the amino acid
        return !for_all_readings(
            template_codes, [&](unsigned x, unsigned y, unsigned z) {
                return amino_acid(covered[0] ? a : x, covered[1] ? b : y,
                                  covered[2] ? c : z) == amino_acid(x, y, z);
            });
    });
}

// whether everything the codon can read is a stop
bool only_stop(const Codon &codes) noexcept {
    // most codons are plain bases and need no list of readings
    if (std::has_single_bit(unsigned{codes[0]}) &&
        std::has_single_bit(unsigned{codes[1]}) &&
        std::has_single_bit(unsigned{codes[2]})) {
        return amino_acid(
                   static_cast<unsigned>(std::countr_zero(unsigned{codes[0]})),
                   static_cast<unsigned>(std::countr_zero(unsigned{codes[1]})),
                   static_cast<unsigned>(
                       std::countr_zero(unsigned{codes[2]}))) == '*';
    }
    return for_all_readings(codes, [](unsigned a, unsigned b, unsigned c) {
        return amino_acid(a, b, c) == '*';
    });
}

} // namespace

char amino_acid(unsigned first, unsigned second, unsigned third) noexcept {
    return genetic_code[(16 * first) + (4 * second) + third];
}

std::optional<std::uint8_t> detect_frame(std::span<const BaseMask> sequence) {
    std::optional<std::uint8_t> found;
    for (std::uint8_t frame = 0; frame < 3; ++frame) {
        bool open = true;
        for (std::size_t at = frame; at + 3 <= sequence.size() && open;
             at += 3) {
            // a coding sequence may end with its stop codon
            if (at + 3 == sequence.size()) {
                break;
            }
            open =
                !only_stop({sequence[at], sequence[at + 1], sequence[at + 2]});
        }
        if (!open) {
            continue;
        }
        if (found) {
            return std::nullopt;
        }
        found = frame;
    }
    return found;
}

bool keeps_amino_acids(const Template &target, const Primer &primer,
                       const Match &match, const Coding &coding,
                       bool reversed) {
    if (match.mismatches == 0 || coding.state == CodingState::not_expressed) {
        return true;
    }
    const auto length = static_cast<std::ptrdiff_t>(target.length());
    const auto size = static_cast<std::ptrdiff_t>(primer.length());
    const auto start = static_cast<std::ptrdiff_t>(match.start);
    // from here on positions are those of the forward strand
    const std::ptrdiff_t first = reversed ? length - start - size : start;
    const auto template_at = [&](std::ptrdiff_t at) -> BaseMask {
        if (at < 0 || at >= length) {
            return any_base;
        }
        return reversed ? complement(target.at(
                              static_cast<std::size_t>(length - 1 - at)))
                        : target.at(static_cast<std::size_t>(at));
    };
    // the position in the primer; it also numbers the bits of the mismatches
    const auto in_primer = [&](std::ptrdiff_t at) {
        return static_cast<std::size_t>(reversed ? first + size - 1 - at
                                                 : at - first);
    };
    for (std::ptrdiff_t at = first; at < first + size; ++at) {
        if (((match.mismatches >> in_primer(at)) & 1U) == 0) {
            continue;
        }
        if (coding.state == CodingState::unknown) {
            return false;
        }
        if (at < static_cast<std::ptrdiff_t>(coding.begin)) {
            continue;
        }
        const std::ptrdiff_t codon = at - ((((at - coding.phase) % 3) + 3) % 3);
        Codon template_codes{};
        Codon product{};
        std::array<bool, 3> covered{};
        for (std::size_t i = 0; i < 3; ++i) {
            const std::ptrdiff_t position =
                codon + static_cast<std::ptrdiff_t>(i);
            template_codes[i] = template_at(position);
            covered[i] = position >= first && position < first + size;
            if (!covered[i]) {
                continue;
            }
            BaseMask bases = primer.at(in_primer(position));
            if (reversed) {
                bases = complement(bases);
            }
            // where the primer matches, its best binding variants share the
            // base
            if (((match.mismatches >> in_primer(position)) & 1U) == 0) {
                bases &= template_codes[i];
            }
            product[i] = bases;
        }
        if (!codon_kept(template_codes, product, covered)) {
            return false;
        }
    }
    return true;
}

} // namespace openprimer
