#include "core/evaluation.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace openprimer {

int tier_of(Property property) noexcept {
    switch (property) {
    case Property::length:
    case Property::gc_clamp:
    case Property::gc_ratio:
    case Property::runs:
    case Property::repeats:
        return 0;
    case Property::hairpin:
        return 1;
    case Property::self_dimer:
        return 2;
    case Property::melting_lowest:
    case Property::melting_highest:
    case Property::melting_enthalpy:
    case Property::melting_entropy:
        return 3;
    }
    return 3;
}

TieredResult tiered_evaluation(PropertyStore &store,
                               const ThermoConditions &conditions,
                               std::span<const std::size_t> rows,
                               std::span<const Limit> limits, ThreadPool &pool,
                               const Control &control) {
    TieredResult result;
    result.failed.assign(rows.size(), -1);
    result.evaluated.assign(limits.size(), 0);
    std::vector<std::size_t> order(limits.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::stable_sort(order, [&](std::size_t a, std::size_t b) {
        return tier_of(limits[a].property) < tier_of(limits[b].property);
    });
    // the positions in `rows` of the primers that are still in
    std::vector<std::size_t> alive(rows.size());
    std::iota(alive.begin(), alive.end(), std::size_t{0});
    for (const std::size_t k : order) {
        if (alive.empty()) {
            break;
        }
        std::vector<std::size_t> asked(alive.size());
        for (std::size_t i = 0; i < alive.size(); ++i) {
            asked[i] = rows[alive[i]];
        }
        const std::vector<double> value =
            store.values(limits[k].property, conditions, asked, pool, control);
        result.evaluated[k] = alive.size();
        std::vector<std::size_t> next;
        next.reserve(alive.size());
        for (std::size_t i = 0; i < alive.size(); ++i) {
            const bool within = !std::isnan(value[i]) &&
                                value[i] >= limits[k].min &&
                                value[i] <= limits[k].max;
            if (within) {
                next.push_back(alive[i]);
            } else {
                result.failed[alive[i]] = static_cast<std::int32_t>(k);
            }
        }
        alive = std::move(next);
    }
    return result;
}

} // namespace openprimer
