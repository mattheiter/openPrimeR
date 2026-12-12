#include "core/hairpin.hpp"

#include <algorithm>
#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>

#include "core/sequence.hpp"
#include "core/variants.hpp"

namespace openprimer {

namespace {

struct QueryHash {
    std::size_t operator()(const HairpinQuery &query) const noexcept {
        return std::hash<std::string_view>()(query.primer) * 1099511628211ULL ^
               std::hash<double>()(query.temperature);
    }
};

struct QueryEqual {
    bool operator()(const HairpinQuery &a,
                    const HairpinQuery &b) const noexcept {
        return a.primer == b.primer && a.temperature == b.temperature;
    }
};

} // namespace

std::optional<PrimerHairpin> primer_hairpin(std::string_view primer,
                                            const ThermoConditions &conditions,
                                            bool structure) {
    if (primer.empty()) {
        return std::nullopt;
    }
    const auto listed = variants(base_masks(primer, "primer"));
    if (!listed || primer.size() > max_structure_length) {
        return std::nullopt;
    }
    PrimerHairpin result;
    constexpr double calories = 1000;
    for (const std::string &variant : *listed) {
        const auto found = structure ? hairpin_drawn(variant, conditions)
                                     : std::optional<DrawnHairpin>();
        double energy = 0;
        std::string pairs;
        if (structure) {
            if (found) {
                energy = found->structure.free_energy / calories;
                pairs = found->pairs;
            }
        } else if (const auto plain = hairpin(variant, conditions)) {
            energy = plain->free_energy / calories;
        }
        // only what holds together counts; an unfolded strand has 0
        if (energy < result.free_energy) {
            result.free_energy = energy;
            result.pairs = std::move(pairs);
        }
    }
    if (structure && result.pairs.empty()) {
        result.pairs.assign(primer.size(), '.');
    }
    return result;
}

std::vector<std::optional<PrimerHairpin>>
primer_hairpins(std::span<const HairpinQuery> queries,
                const ThermoConditions &conditions, bool structure,
                ThreadPool &pool, const Control &control) {
    std::unordered_map<HairpinQuery, std::size_t, QueryHash, QueryEqual> known;
    std::vector<std::size_t> first; // of every distinct query
    std::vector<std::size_t> which(queries.size());
    for (std::size_t i = 0; i < queries.size(); ++i) {
        const auto added = known.emplace(queries[i], first.size());
        if (added.second) {
            first.push_back(i);
        }
        which[i] = added.first->second;
    }
    std::vector<std::optional<PrimerHairpin>> distinct(first.size());
    pool.parallel_for(
        first.size(), 16,
        [&](const Chunk &chunk) {
            for (std::size_t i = chunk.begin;
                 i < chunk.end && !chunk.stop.requested(); ++i) {
                ThermoConditions own = conditions;
                own.temperature = queries[first[i]].temperature;
                try {
                    distinct[i] = primer_hairpin(queries[first[i]].primer, own,
                                                 structure);
                } catch (const std::invalid_argument &problem) {
                    throw std::invalid_argument("query " +
                                                std::to_string(first[i] + 1) +
                                                ": " + problem.what());
                }
            }
        },
        control);
    std::vector<std::optional<PrimerHairpin>> result(queries.size());
    for (std::size_t i = 0; i < queries.size(); ++i) {
        result[i] = distinct[which[i]];
    }
    return result;
}

} // namespace openprimer
