#include "core/search.hpp"

#include <limits>
#include <utility>

namespace openprimer {

TemplateSet::TemplateSet(std::vector<Template> templates)
    : templates_(std::move(templates)) {
    constexpr std::size_t limit = std::numeric_limits<std::uint32_t>::max();
    if (templates_.size() > limit) {
        throw InvalidSequence("too many templates");
    }
    std::size_t words = 0;
    offsets_.reserve(templates_.size());
    for (const Template &target : templates_) {
        if (target.length() > limit) {
            throw InvalidSequence("sequence '" + target.name() +
                                  "' is too long to be searched");
        }
        offsets_.push_back(words);
        words += (target.length() / word_bits) + 2;
    }
    for (auto &plane : planes_) {
        plane.assign(words, 0);
    }
    for (std::size_t t = 0; t < templates_.size(); ++t) {
        const Template &target = templates_[t];
        for (std::size_t at = 0; at <= target.length(); at += word_bits) {
            const std::size_t word = offsets_[t] + (at / word_bits);
            std::array<std::uint64_t, base_count> bases{};
            for (std::size_t base = 0; base < base_count; ++base) {
                bases[base] = target.window(base, at);
            }
            for (unsigned code = 1; code <= any_base; ++code) {
                std::uint64_t shared = 0;
                for (std::size_t base = 0; base < base_count; ++base) {
                    if (((code >> base) & 1U) != 0) {
                        shared |= bases[base];
                    }
                }
                planes_[code - 1U][word] = shared;
            }
        }
    }
}

} // namespace openprimer
