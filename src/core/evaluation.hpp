#ifndef OPENPRIMER_CORE_EVALUATION_HPP
#define OPENPRIMER_CORE_EVALUATION_HPP

// Tiered evaluation of primers against limits (ticket E5-02).
//
// The properties are computed from the cheapest to the most expensive, and
// only for the primers that passed everything before. A primer that fails a
// limit is not looked at again, so an expensive property is computed for the
// survivors only. What is computed stays in the store, so a later call
// (another limit, a complete evaluation) does not compute it again.
//
// The order of the tiers follows the measured cost of one value (i7-10510U,
// four threads, 100,000 random 22-mers: string properties 0.8 us, hairpin 5.2
// us, self dimer 29 us, melting temperature 31 us; dev/benchmarks/validation/
// tier_costs.R). Results do not depend on the order of the limits or on the
// number of threads.

#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

#include "core/execution.hpp"
#include "core/property_store.hpp"
#include "core/thermo.hpp"

namespace openprimer {

// A property has to lie within [min, max]. A primer without a value (a
// sequence too long for the model, too many variants) fails.
struct Limit {
    Property property;
    double min = -std::numeric_limits<double>::infinity();
    double max = std::numeric_limits<double>::infinity();
};

// The tier of a property: lower is cheaper and goes first.
int tier_of(Property property) noexcept;

struct TieredResult {
    // for each row, in the order given, the index of the first limit (in the
    // order they were given) that it fails in tier order; -1 if it passes all
    std::vector<std::int32_t> failed;
    // for each limit, as given: for how many rows it was looked at
    std::vector<std::size_t> evaluated;
};

TieredResult tiered_evaluation(PropertyStore &store,
                               const ThermoConditions &conditions,
                               std::span<const std::size_t> rows,
                               std::span<const Limit> limits, ThreadPool &pool,
                               const Control &control = {});

} // namespace openprimer

#endif
