#include "core/melting.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "core/sequence.hpp"
#include "core/variants.hpp"

extern "C" {
#include "primer3/oligotm.h"
}

namespace openprimer {

namespace {

struct Single {
    double temperature;
    double enthalpy;
    double entropy;
};

Single melt_variant(const std::string &variant,
                    const ThermoConditions &conditions) {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    if (variant.size() <= max_structure_length) {
        const auto found =
            duplex(variant, reverse_complement(variant, "primer"), conditions);
        if (found) {
            return {found->melting, found->enthalpy, found->entropy};
        }
    }
    // the same model as thal, for any length, without the energies
    const tm_ret result =
        oligotm(variant.c_str(), conditions.oligo, conditions.monovalent,
                conditions.divalent, conditions.dntp, 0, 0.6, 0,
                santalucia_auto, santalucia, 0);
    // oligotm gives an error value for sequences over its length limit
    if (result.Tm == OLIGOTM_ERROR) {
        return {nan, nan, nan};
    }
    return {result.Tm, nan, nan};
}

} // namespace

std::optional<Melting> melting(std::string_view primer,
                               const ThermoConditions &conditions) {
    if (primer.empty()) {
        return std::nullopt;
    }
    const auto listed = variants(base_masks(primer, "primer"));
    if (!listed) {
        return std::nullopt;
    }
    // a primer with k variants is a mixture: each variant is at oligo / k
    ThermoConditions diluted = conditions;
    diluted.oligo /= static_cast<double>(listed->size());
    Melting result;
    result.lowest = std::numeric_limits<double>::infinity();
    result.highest = -std::numeric_limits<double>::infinity();
    for (const std::string &variant : *listed) {
        const Single one = melt_variant(variant, diluted);
        if (std::isnan(one.temperature)) {
            // no temperature for a variant: none for the primer
            return std::nullopt;
        }
        result.highest = std::max(result.highest, one.temperature);
        if (one.temperature < result.lowest) {
            result.lowest = one.temperature;
            result.enthalpy = one.enthalpy;
            result.entropy = one.entropy;
        }
    }
    return result;
}

std::vector<std::optional<Melting>>
melting_temperatures(std::span<const std::string_view> primers,
                     const ThermoConditions &conditions, ThreadPool &pool,
                     const Control &control) {
    std::unordered_map<std::string_view, std::size_t> known;
    std::vector<std::size_t> first; // of every distinct sequence
    std::vector<std::size_t> which(primers.size());
    for (std::size_t i = 0; i < primers.size(); ++i) {
        const auto added = known.emplace(primers[i], first.size());
        if (added.second) {
            first.push_back(i);
        }
        which[i] = added.first->second;
    }
    std::vector<std::optional<Melting>> distinct(first.size());
    pool.parallel_for(
        first.size(), 16,
        [&](const Chunk &chunk) {
            for (std::size_t i = chunk.begin;
                 i < chunk.end && !chunk.stop.requested(); ++i) {
                try {
                    distinct[i] = melting(primers[first[i]], conditions);
                } catch (const std::invalid_argument &problem) {
                    throw std::invalid_argument("query " +
                                                std::to_string(first[i] + 1) +
                                                ": " + problem.what());
                }
            }
        },
        control);
    std::vector<std::optional<Melting>> result(primers.size());
    for (std::size_t i = 0; i < primers.size(); ++i) {
        result[i] = distinct[which[i]];
    }
    return result;
}

} // namespace openprimer
