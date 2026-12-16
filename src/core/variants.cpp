#include "core/variants.hpp"

#include <array>
#include <stdexcept>
#include <utility>

namespace openprimer {

namespace {

// the bases at one position of a variant, one for each of the sequences
using Choice = std::array<char, 2>;

// all combinations of one choice per position, or nothing beyond the limit
std::optional<std::vector<std::array<std::string, 2>>>
combine(const std::vector<std::vector<Choice>> &positions, std::size_t limit) {
    std::size_t count = 1;
    for (const auto &choices : positions) {
        // no position has more than 16 choices, so this cannot overflow
        count *= choices.size();
        if (count > limit) {
            return std::nullopt;
        }
    }
    std::vector<std::array<std::string, 2>> result(count);
    // the last position changes fastest
    std::size_t repeat = count;
    for (const auto &choices : positions) {
        repeat /= choices.size();
        for (std::size_t i = 0; i < count; ++i) {
            const Choice &choice = choices[(i / repeat) % choices.size()];
            result[i][0] += choice[0];
            result[i][1] += choice[1];
        }
    }
    return result;
}

std::vector<char> bases(BaseMask code) {
    std::vector<char> result;
    for (std::size_t base = 0; base < base_count; ++base) {
        if ((code >> base) & 1U) {
            result.push_back(base_symbol(static_cast<BaseMask>(1U << base)));
        }
    }
    if (result.empty()) {
        throw std::invalid_argument("a code stands for no base");
    }
    return result;
}

} // namespace

std::optional<std::vector<std::string>>
variants(std::span<const BaseMask> codes, std::size_t limit) {
    std::vector<std::vector<Choice>> positions;
    positions.reserve(codes.size());
    for (const BaseMask code : codes) {
        auto &choices = positions.emplace_back();
        for (const char base : bases(code)) {
            choices.push_back({base, base});
        }
    }
    auto combined = combine(positions, limit);
    if (!combined) {
        return std::nullopt;
    }
    std::vector<std::string> result;
    result.reserve(combined->size());
    for (auto &one : *combined) {
        result.push_back(std::move(one[0]));
    }
    return result;
}

std::optional<std::vector<std::string>>
oligo_variants(std::string_view oligo, std::string_view name,
               std::size_t limit) {
    std::string paired(oligo);
    std::vector<std::size_t> unpaired;
    for (std::size_t i = 0; i < paired.size(); ++i) {
        if (paired[i] == unpaired_symbol) {
            paired[i] = 'A';
            unpaired.push_back(i);
        }
    }
    auto result = variants(base_masks(paired, name), limit);
    if (result) {
        for (std::string &variant : *result) {
            for (const std::size_t position : unpaired) {
                variant[position] = 'N';
            }
        }
    }
    return result;
}

namespace {

std::vector<std::vector<Choice>> site_choices(std::span<const BaseMask> primer,
                                              std::span<const BaseMask> site,
                                              bool paired_only) {
    std::vector<std::vector<Choice>> positions;
    positions.reserve(primer.size());
    for (std::size_t i = 0; i < primer.size(); ++i) {
        auto &choices = positions.emplace_back();
        const auto shared = static_cast<BaseMask>(primer[i] & site[i]);
        if (paired_only && shared != 0) {
            for (const char base : bases(shared)) {
                choices.push_back({base, base});
            }
            continue;
        }
        for (const char one : bases(primer[i])) {
            for (const char two : bases(site[i])) {
                choices.push_back({one, two});
            }
        }
    }
    return positions;
}

} // namespace

std::optional<std::vector<SiteVariant>>
site_variants(std::span<const BaseMask> primer, std::span<const BaseMask> site,
              std::size_t limit) {
    if (primer.size() != site.size()) {
        throw std::invalid_argument("a primer and its site differ in length");
    }
    auto combined = combine(site_choices(primer, site, false), limit);
    if (!combined) {
        combined = combine(site_choices(primer, site, true), limit);
    }
    if (!combined) {
        return std::nullopt;
    }
    std::vector<SiteVariant> result;
    result.reserve(combined->size());
    for (auto &one : *combined) {
        result.push_back({std::move(one[0]), std::move(one[1])});
    }
    return result;
}

} // namespace openprimer
