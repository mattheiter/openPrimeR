#include "core/duplex_energy.hpp"

#include <algorithm>
#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "core/variants.hpp"

namespace openprimer {

namespace {

struct PairHash {
    std::size_t operator()(const BindingPair &pair) const noexcept {
        const std::hash<std::string_view> hash;
        // the multiplier keeps (a, b) and (b, a) apart
        return (hash(pair.primer) * 1099511628211ULL) ^ hash(pair.site);
    }
};

struct PairEqual {
    bool operator()(const BindingPair &a, const BindingPair &b) const noexcept {
        return a.primer == b.primer && a.site == b.site;
    }
};

} // namespace

std::optional<double> binding_energy(std::span<const BaseMask> primer,
                                     std::span<const BaseMask> site,
                                     const ThermoConditions &conditions) {
    if (primer.size() != site.size()) {
        throw std::invalid_argument("a primer and its site differ in length");
    }
    // nothing to bind, or too long for the model: no energy
    if (primer.empty() || primer.size() > max_structure_length) {
        return std::nullopt;
    }
    const auto listed = site_variants(primer, site);
    if (!listed) {
        return std::nullopt;
    }
    double lowest = std::numeric_limits<double>::infinity();
    for (const SiteVariant &variant : *listed) {
        const auto found =
            duplex(variant.primer, reverse_complement(variant.site, "site"),
                   conditions);
        constexpr double calories = 1000;
        lowest = std::min(lowest, found ? found->free_energy / calories : 0.0);
    }
    return lowest;
}

std::vector<double> binding_energies(std::span<const BindingPair> pairs,
                                     const ThermoConditions &conditions,
                                     ThreadPool &pool, const Control &control) {
    std::unordered_map<BindingPair, std::size_t, PairHash, PairEqual> known;
    std::vector<std::size_t> first; // of every distinct pair
    std::vector<std::size_t> which(pairs.size());
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        const auto added = known.emplace(pairs[i], first.size());
        if (added.second) {
            first.push_back(i);
        }
        which[i] = added.first->second;
    }
    std::vector<double> distinct(first.size(),
                                 std::numeric_limits<double>::quiet_NaN());
    // a duplex takes about 0.1 ms, so small chunks balance well
    pool.parallel_for(
        first.size(), 16,
        [&](const Chunk &chunk) {
            for (std::size_t i = chunk.begin;
                 i < chunk.end && !chunk.stop.requested(); ++i) {
                const BindingPair &pair = pairs[first[i]];
                const std::string number = std::to_string(first[i] + 1);
                const auto energy = binding_energy(
                    base_masks(pair.primer, "primer " + number),
                    base_masks(pair.site, "site " + number), conditions);
                if (energy) {
                    distinct[i] = *energy;
                }
            }
        },
        control);
    std::vector<double> result(pairs.size());
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        result[i] = distinct[which[i]];
    }
    return result;
}

} // namespace openprimer
