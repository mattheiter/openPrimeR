#include "core/conditions.hpp"

#include <cmath>
#include <initializer_list>
#include <stdexcept>

namespace openprimer {

ThermoConditions thermo_conditions(const PcrConditions &pcr,
                                   double temperature) {
    for (const double value :
         {pcr.sodium, pcr.magnesium, pcr.potassium, pcr.tris, pcr.dntp,
          pcr.primer, pcr.template_dna}) {
        if (!std::isfinite(value) || value < 0) {
            throw std::invalid_argument(
                "concentrations must be finite and not negative");
        }
    }
    constexpr double milli = 1e3;
    constexpr double nano = 1e9;
    ThermoConditions conditions;
    conditions.monovalent =
        milli * (pcr.sodium + pcr.potassium + (pcr.tris / 2));
    conditions.divalent = milli * pcr.magnesium;
    conditions.dntp = milli * pcr.dntp;
    conditions.oligo = nano * pcr.primer;
    conditions.temperature = temperature;
    if (conditions.oligo <= 0 || !(temperature > 0) ||
        (conditions.monovalent == 0 &&
         conditions.divalent <= conditions.dntp)) {
        throw std::invalid_argument(
            "a primer concentration, a temperature above 0 K and monovalent "
            "cations, or more magnesium than dNTPs, are needed");
    }
    return conditions;
}

} // namespace openprimer
