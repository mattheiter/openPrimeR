#include "core/sequence.hpp"

#include <bit>
#include <utility>

namespace openprimer {

namespace {

// IUPAC codes ordered by their mask, from 1 to 15
constexpr std::string_view symbols = "ACMGRSVTWYHKDBN";

std::string invalid_symbol(std::string_view name, char symbol,
                           std::size_t position) {
    const auto byte = static_cast<unsigned char>(symbol);
    const bool printable = byte >= 32 && byte < 127;
    return "sequence '" + std::string(name) + "': invalid " +
           (printable ? "symbol '" + std::string(1, symbol) + "'"
                      : "byte " + std::to_string(byte)) +
           " at position " + std::to_string(position + 1);
}

BaseMask checked_mask(std::string_view sequence, std::size_t position,
                      std::string_view name) {
    const BaseMask mask = base_mask(sequence[position]);
    if (mask == 0) {
        throw InvalidSequence(
            invalid_symbol(name, sequence[position], position));
    }
    return mask;
}

// A and T swap, C and G swap
BaseMask complement(BaseMask mask) {
    unsigned result = 0;
    for (unsigned base = 0; base < base_count; ++base) {
        if (((mask >> base) & 1U) != 0) {
            result |= 1U << (base_count - 1 - base);
        }
    }
    return static_cast<BaseMask>(result);
}

} // namespace

BaseMask base_mask(char symbol) noexcept {
    const char upper = symbol >= 'a' && symbol <= 'z'
                           ? static_cast<char>(symbol - 'a' + 'A')
                           : symbol;
    const auto at = symbols.find(upper);
    return at == std::string_view::npos ? BaseMask{0}
                                        : static_cast<BaseMask>(at + 1);
}

char base_symbol(BaseMask mask) noexcept {
    return mask == 0 || mask > any_base ? '?' : symbols[mask - 1U];
}

std::vector<BaseMask> base_masks(std::string_view sequence,
                                 std::string_view name) {
    std::vector<BaseMask> result(sequence.size());
    for (std::size_t i = 0; i < sequence.size(); ++i) {
        result[i] = checked_mask(sequence, i, name);
    }
    return result;
}

std::string reverse_complement(std::string_view sequence,
                               std::string_view name) {
    std::string result(sequence.size(), ' ');
    for (std::size_t i = 0; i < sequence.size(); ++i) {
        result[sequence.size() - 1 - i] =
            base_symbol(complement(checked_mask(sequence, i, name)));
    }
    return result;
}

Region mirrored(Region region, std::size_t length) {
    if (region.begin > region.end || region.end > length) {
        throw InvalidSequence("region outside the sequence");
    }
    return {length - region.end, length - region.begin};
}

Primer::Primer(std::string_view sequence, std::string_view name)
    : length_(sequence.size()) {
    if (sequence.empty() || sequence.size() > max_primer_length) {
        throw InvalidSequence(
            "primer '" + std::string(name) + "' has " +
            std::to_string(sequence.size()) + " positions; 1 to " +
            std::to_string(max_primer_length) + " are supported");
    }
    for (std::size_t i = 0; i < sequence.size(); ++i) {
        const unsigned mask = checked_mask(sequence, i, name);
        for (std::size_t base = 0; base < base_count; ++base) {
            planes_[base] |= static_cast<std::uint64_t>((mask >> base) & 1U)
                             << i;
        }
    }
}

BaseMask Primer::at(std::size_t position) const {
    if (position >= length_) {
        throw std::out_of_range("primer position");
    }
    unsigned mask = 0;
    for (std::size_t base = 0; base < base_count; ++base) {
        mask |= static_cast<unsigned>((planes_[base] >> position) & 1U) << base;
    }
    return static_cast<BaseMask>(mask);
}

Template::Template(std::string_view sequence, std::string name, Region allowed)
    : name_(std::move(name)), length_(sequence.size()), allowed_(allowed) {
    if (allowed.begin > allowed.end || allowed.end > sequence.size()) {
        throw InvalidSequence("sequence '" + name_ +
                              "': allowed region outside the sequence");
    }
    // one word more than needed, so that a window can always read two words
    const std::size_t words = (length_ / word_bits) + 2;
    for (auto &plane : planes_) {
        plane.assign(words, 0);
    }
    n_plane_.assign(words, 0);
    for (std::size_t i = 0; i < length_; ++i) {
        const unsigned mask = checked_mask(sequence, i, name_);
        const std::size_t word = i / word_bits;
        const std::size_t bit = i % word_bits;
        for (std::size_t base = 0; base < base_count; ++base) {
            planes_[base][word] |=
                static_cast<std::uint64_t>((mask >> base) & 1U) << bit;
        }
        n_plane_[word] |= static_cast<std::uint64_t>(mask == any_base) << bit;
    }
}

BaseMask Template::at(std::size_t position) const {
    if (position >= length_) {
        throw std::out_of_range("template position");
    }
    unsigned mask = 0;
    for (std::size_t base = 0; base < base_count; ++base) {
        mask |= static_cast<unsigned>(window(base, position) & 1U) << base;
    }
    return static_cast<BaseMask>(mask);
}

std::uint64_t Template::extract(const Plane &plane, std::size_t position) {
    const std::size_t word = position / word_bits;
    const std::size_t shift = position % word_bits;
    // shifting in two steps keeps a shift of 0 defined
    return (plane[word] >> shift) |
           ((plane[word + 1] << 1U) << (word_bits - 1 - shift));
}

std::uint64_t Template::window(std::size_t base, std::size_t position) const {
    return extract(planes_.at(base), position);
}

int Template::n_count(std::size_t position, std::size_t count) const {
    const std::uint64_t used = count >= word_bits
                                   ? ~std::uint64_t{0}
                                   : (std::uint64_t{1} << count) - 1;
    return std::popcount(extract(n_plane_, position) & used);
}

} // namespace openprimer
