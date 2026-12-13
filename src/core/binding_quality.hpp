#ifndef OPENPRIMER_CORE_BINDING_QUALITY_HPP
#define OPENPRIMER_CORE_BINDING_QUALITY_HPP

// How well a primer binds a site that covers a template, as a weight in [0, 1].
//
// The weight is 0 at the free energy cutoff of the coverage gate and rises
// linearly to 1 at the saturation level, a few kcal/mol below it; stronger
// binding earns nothing more, so that the reward does not favour ever more
// GC-rich primers. A site with mismatches counts a fixed factor less. The
// weight belongs to a pair of primer and site and does not change as a set
// grows, so a gain made of such weights still only shrinks.

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace openprimer {

struct QualityRules {
    // kcal/mol at the temperature of the gate: the coverage gate, and the
    // level at which the ramp ends
    double cutoff = -11;
    double saturation = -15;
    double mismatch_factor = 0.5; // for a site with any mismatch

    // the same ramp with both ends moved by `by` kcal/mol
    [[nodiscard]] QualityRules shifted(double by) const {
        QualityRules moved = *this;
        moved.cutoff += by;
        moved.saturation += by;
        return moved;
    }

    void check() const {
        if (!(saturation < cutoff)) {
            throw std::invalid_argument(
                "the saturation level must be below the cutoff");
        }
        if (!(mismatch_factor >= 0 && mismatch_factor <= 1)) {
            throw std::invalid_argument(
                "the mismatch factor must be between 0 and 1");
        }
    }
};

// 0 for a free energy that is not a number (no binding energy known)
[[nodiscard]] inline double binding_quality(double free_energy,
                                            unsigned mismatches,
                                            const QualityRules &rules) {
    if (std::isnan(free_energy)) {
        return 0;
    }
    const double ramp = std::clamp((rules.cutoff - free_energy) /
                                       (rules.cutoff - rules.saturation),
                                   0.0, 1.0);
    return mismatches == 0 ? ramp : ramp * rules.mismatch_factor;
}

} // namespace openprimer

#endif
