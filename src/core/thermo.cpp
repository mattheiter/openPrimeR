#include "core/thermo.hpp"

#include <algorithm>
#include <cerrno>
#include <cfloat>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <new>
#include <string>

extern "C" {
#include "primer3/thal.h"
}

namespace openprimer {

namespace {

std::string checked_strand(std::string_view strand) {
    if (strand.empty() || strand.size() > max_strand_length) {
        throw std::invalid_argument("a strand has 1 to " +
                                    std::to_string(max_strand_length) +
                                    " bases");
    }
    if (strand.find_first_not_of("ACGTacgt") != std::string_view::npos) {
        throw std::invalid_argument("strands consist of A, C, G and T: " +
                                    std::string(strand));
    }
    return std::string(strand);
}

void check(const ThermoConditions &conditions) {
    const auto concentration = [](double value) {
        return std::isfinite(value) && value >= 0;
    };
    if (!concentration(conditions.monovalent) ||
        !concentration(conditions.divalent) ||
        !concentration(conditions.dntp) || !concentration(conditions.oligo) ||
        conditions.oligo == 0 || !std::isfinite(conditions.temperature) ||
        conditions.temperature <= 0) {
        throw std::invalid_argument(
            "concentrations must not be negative, the oligonucleotide "
            "concentration and the temperature must be positive");
    }
    // thal takes the logarithm of the cations that are not bound to dNTPs
    if (conditions.monovalent == 0 && conditions.divalent <= conditions.dntp) {
        throw std::invalid_argument(
            "there must be monovalent cations, or more divalent cations than "
            "dNTPs");
    }
}

std::optional<Structure> run(const std::string &first,
                             const std::string &second,
                             const ThermoConditions &conditions,
                             thal_alignment_type type) {
    check(conditions);
    // every member listed: the enum has no zero, and compilers warn otherwise
    thal_args arguments{thal_any, 0, 0, 0, 0, 0, 0, 0};
    set_thal_default_args(&arguments);
    arguments.type = type;
    arguments.mv = conditions.monovalent;
    arguments.dv = conditions.divalent;
    arguments.dntp = conditions.dntp;
    arguments.dna_conc = conditions.oligo;
    arguments.temp = conditions.temperature;
    arguments.dimer = type == thal_hairpin ? 0 : 1;
    thal_results result{};
    // thal leaves the energy alone where it finds no structure
    result.dg = std::numeric_limits<double>::quiet_NaN();
    const auto bytes = [](const std::string &strand) {
        return reinterpret_cast<const unsigned char *>(strand.c_str());
    };
    thal(bytes(first), bytes(second), &arguments, THL_FAST, &result);
    const int error = errno;
    std::free(result.sec_struct);
    if (result.temp == THAL_ERROR_SCORE) {
        if (error == ENOMEM) {
            throw std::bad_alloc();
        }
        throw ThermoError(std::string("thal failed: ") + result.msg);
    }
    if (std::isnan(result.dg)) {
        return std::nullopt;
    }
    return Structure{result.dg, result.dh, result.ds, result.temp};
}

} // namespace

std::optional<Structure> duplex(std::string_view first, std::string_view second,
                                const ThermoConditions &conditions,
                                Alignment alignment) {
    const std::string one = checked_strand(first);
    const std::string two = checked_strand(second);
    if (std::min(one.size(), two.size()) > max_structure_length) {
        throw std::invalid_argument("one of two strands may have at most " +
                                    std::to_string(max_structure_length) +
                                    " bases");
    }
    thal_alignment_type type = thal_any;
    if (alignment == Alignment::first_end) {
        type = thal_end1;
    } else if (alignment == Alignment::second_end) {
        type = thal_end2;
    }
    return run(one, two, conditions, type);
}

std::optional<Structure> hairpin(std::string_view strand,
                                 const ThermoConditions &conditions) {
    const std::string one = checked_strand(strand);
    if (one.size() > max_structure_length) {
        throw std::invalid_argument("a folded strand may have at most " +
                                    std::to_string(max_structure_length) +
                                    " bases");
    }
    return run(one, one, conditions, thal_hairpin);
}

} // namespace openprimer
