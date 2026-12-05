#ifndef OPENPRIMER_CORE_SEQUENCE_HPP
#define OPENPRIMER_CORE_SEQUENCE_HPP

// DNA sequences with IUPAC codes, encoded as one bit plane per base. The core
// knows no forward or reverse primers: templates arrive oriented, and the
// reverse direction is prepared by the caller with reverse_complement() and
// mirrored().

#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace openprimer {

// the bases a symbol stands for: bit 0 A, bit 1 C, bit 2 G, bit 3 T
using BaseMask = std::uint8_t;

constexpr std::size_t base_count = 4;
constexpr BaseMask any_base = 15;
constexpr std::size_t max_primer_length = 64;
constexpr std::size_t word_bits = 64;

// 0 for anything but an IUPAC code in either case; gaps are not codes
BaseMask base_mask(char symbol) noexcept;

// the upper case IUPAC code of a mask from 1 to 15
char base_symbol(BaseMask mask) noexcept;

struct InvalidSequence : std::invalid_argument {
    using std::invalid_argument::invalid_argument;
};

// the mask of every position; throws InvalidSequence, naming the sequence
std::vector<BaseMask> base_masks(std::string_view sequence,
                                 std::string_view name);

// upper case; throws InvalidSequence, naming the sequence
std::string reverse_complement(std::string_view sequence,
                               std::string_view name);

// positions [begin, end) of a sequence
struct Region {
    std::size_t begin = 0;
    std::size_t end = 0;
    bool operator==(const Region &) const = default;
};

// the same positions on the reverse complement of a sequence of this length
Region mirrored(Region region, std::size_t length);

class Primer {
public:
    // 1 to max_primer_length IUPAC codes
    Primer(std::string_view sequence, std::string_view name);

    [[nodiscard]] std::size_t length() const noexcept { return length_; }
    // bit i is set if position i can be this base
    [[nodiscard]] std::uint64_t plane(std::size_t base) const {
        return planes_.at(base);
    }
    [[nodiscard]] BaseMask at(std::size_t position) const;

private:
    std::array<std::uint64_t, base_count> planes_{};
    std::size_t length_ = 0;
};

// a template in the orientation in which primers are searched on it
class Template {
public:
    // throws InvalidSequence for other symbols or a region outside the sequence
    Template(std::string_view sequence, std::string name, Region allowed);

    [[nodiscard]] const std::string &name() const noexcept { return name_; }
    [[nodiscard]] std::size_t length() const noexcept { return length_; }
    [[nodiscard]] Region allowed() const noexcept { return allowed_; }
    [[nodiscard]] BaseMask at(std::size_t position) const;

    // 64 positions of a plane from `position` on; bit i is position + i, and
    // positions past the end are zero. `position` must not exceed length().
    [[nodiscard]] std::uint64_t window(std::size_t base,
                                       std::size_t position) const;
    // how many of `count` positions (at most 64) from `position` on are N
    [[nodiscard]] int n_count(std::size_t position, std::size_t count) const;

private:
    using Plane = std::vector<std::uint64_t>;

    [[nodiscard]] static std::uint64_t extract(const Plane &plane,
                                               std::size_t position);

    std::array<Plane, base_count> planes_;
    Plane n_plane_;
    std::string name_;
    std::size_t length_ = 0;
    Region allowed_;
};

} // namespace openprimer

#endif
