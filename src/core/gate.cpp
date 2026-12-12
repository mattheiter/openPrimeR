#include "core/gate.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <optional>

#include "core/duplex_energy.hpp"
#include "core/matching.hpp"

extern "C" {
// thal's table of the stacks next to a single mismatch (thal_internal.h)
extern double stackint2Entropies[5][5][5][5];
extern double stackint2Enthalpies[5][5][5][5];
}

namespace openprimer {

namespace {

constexpr double body_temperature = 310.15;
// energies of a worker that are kept at most
constexpr std::size_t max_known = std::size_t{1} << 18U;

struct Parameters {
    double enthalpy; // kcal/mol
    double entropy;  // cal/(mol K)
};

// Watson-Crick stacks of SantaLucia (1998) by the two bases of the primer, 5'
// to 3', each 0 A, 1 C, 2 G, 3 T; the values of thal
constexpr std::array<Parameters, 16> stacks{{
    {-7.9, -22.2},
    {-8.4, -22.4},
    {-7.8, -21.0},
    {-7.2, -20.4}, // AA AC AG AT
    {-8.5, -22.7},
    {-8.0, -19.9},
    {-10.6, -27.2},
    {-7.8, -21.0}, // CA CC CG CT
    {-8.2, -22.2},
    {-9.8, -24.4},
    {-8.0, -19.9},
    {-8.4, -22.4}, // GA GC GG GT
    {-7.2, -21.3},
    {-8.2, -22.2},
    {-8.5, -22.7},
    {-7.9, -22.2} // TA TC TG TT
}};
constexpr Parameters initiation{0.2, -5.6};
constexpr Parameters terminal_at{2.2, 6.9};
// thal adds it where a primer that is its own reverse complement binds itself
constexpr double symmetry_entropy = -1.4;

// whether some variant of the primer is its own reverse complement
bool may_be_symmetric(std::span<const BaseMask> primer) noexcept {
    const std::size_t length = primer.size();
    if (length % 2 != 0) {
        return false;
    }
    for (std::size_t i = 0; i < length / 2; ++i) {
        const BaseMask other = primer[length - 1 - i];
        // A and T, C and G: the order of the bits reversed
        const auto complement =
            static_cast<BaseMask>(((other & 1U) << 3U) | ((other & 2U) << 1U) |
                                  ((other & 4U) >> 1U) | ((other & 8U) >> 3U));
        if ((primer[i] & complement) == 0) {
            return false;
        }
    }
    return true;
}

// the base a paired position is taken to have: C or G before A or T, since
// their pairs are the stronger ones; any would give a bound
unsigned chosen_base(unsigned shared) noexcept {
    constexpr unsigned strong = 6; // C and G
    const unsigned preferred =
        (shared & strong) != 0 ? shared & strong : shared;
    return static_cast<unsigned>(std::countr_zero(preferred));
}

} // namespace

double bound_energy(std::span<const BaseMask> primer,
                    std::span<const BaseMask> site,
                    const ThermoConditions &conditions) {
    if (primer.size() != site.size()) {
        throw std::invalid_argument("a primer and its site differ in length");
    }
    // the salt correction of thal for each pair after the first
    const double divalent =
        conditions.divalent <= 0
            ? 0
            : std::max(0.0, conditions.divalent - conditions.dntp);
    const double salt =
        0.368 *
        std::log((conditions.monovalent + (120 * std::sqrt(divalent))) / 1000);
    const double start_entropy =
        initiation.entropy +
        (may_be_symmetric(primer) ? symmetry_entropy : 0.0);
    const auto free_energy = [](double enthalpy, double entropy) {
        return enthalpy - (body_temperature * entropy / 1000);
    };
    const double at_end =
        free_energy(terminal_at.enthalpy, terminal_at.entropy);
    double best = std::numeric_limits<double>::infinity();
    // the lowest energy of a chain of runs whose last pair is the position
    // before (1) or two before (2), without what that pair costs as an end;
    // `run` if the last run has two pairs or more, `single` if it has one
    const double none = std::numeric_limits<double>::infinity();
    double run = none;
    double single = none;
    double run_two_before = none;
    std::array<unsigned, 3> first{};  // chosen bases of the primer
    std::array<unsigned, 3> second{}; // and of the strand under it
    bool paired = false;
    for (std::size_t i = 0; i < primer.size(); ++i) {
        const auto shared = static_cast<unsigned>(primer[i] & site[i]);
        first = {first[1], first[2], 0};
        second = {second[1], second[2], 0};
        const double ending = run;
        if (shared == 0) {
            first[2] = static_cast<unsigned>(
                std::countr_zero(static_cast<unsigned>(primer[i])));
            second[2] = 3 - static_cast<unsigned>(std::countr_zero(
                                static_cast<unsigned>(site[i])));
            paired = false;
            run = none;
            single = none;
            run_two_before = ending;
            continue;
        }
        const unsigned base = chosen_base(shared);
        first[2] = base;
        second[2] = 3 - base;
        const bool weak = base == 0 || base == 3; // A or T
        double started = free_energy(initiation.enthalpy, start_entropy) +
                         (weak ? at_end : 0.0);
        double extended = none;
        if (paired) {
            const Parameters &stack = stacks[(4 * first[1]) + base];
            extended = std::min(run, single) +
                       free_energy(stack.enthalpy, stack.entropy + salt);
            best = std::min(best, extended + (weak ? at_end : 0.0));
        } else if (run_two_before < none) {
            // one mismatch since the last run
            const double enthalpy =
                stackint2Enthalpies[first[0]][first[1]][second[0]][second[1]] +
                stackint2Enthalpies[second[2]][second[1]][first[2]][first[1]];
            const double entropy =
                stackint2Entropies[first[0]][first[1]][second[0]][second[1]] +
                stackint2Entropies[second[2]][second[1]][first[2]][first[1]];
            if (std::isfinite(enthalpy) && enthalpy < 1e100) {
                started = std::min(
                    started, run_two_before +
                                 free_energy(enthalpy / 1000, entropy + salt));
            }
        }
        run = extended;
        single = started;
        run_two_before = none;
        paired = true;
    }
    return best;
}

BindingGate::BindingGate(std::span<const Primer> primers,
                         const TemplateSet &templates,
                         const ThermoConditions &conditions,
                         const GateRules &rules, unsigned workers,
                         std::shared_ptr<EnergyCache> cache)
    : primers_(primers), templates_(&templates), conditions_(conditions),
      rules_(rules),
      cache_(cache ? std::move(cache) : std::make_shared<EnergyCache>()),
      workers_(std::max(workers, 1U)) {
    conditions_.temperature = body_temperature;
}

bool BindingGate::passes(unsigned worker, const Match &match) {
    Worker &own = workers_.at(worker);
    const Primer &primer = primers_[match.primer];
    const std::size_t length = primer.length();
    if ((match.mismatches &
         required_positions(rules_.required_3prime, length)) != 0) {
        ++own.counts.three_prime;
        return false;
    }
    const Template &target = (*templates_)[match.template_index];
    own.primer.resize(length);
    own.site.resize(length);
    for (std::size_t i = 0; i < length; ++i) {
        own.primer[i] = primer.at(i);
        own.site[i] = target.at(match.start + i);
    }
    // the bases of both; the length of the key tells primers of equal bytes
    // apart
    own.key.assign(own.primer.begin(), own.primer.end());
    own.key.append(own.site.begin(), own.site.end());
    if (simple_energy(own) <= rules_.max_free_energy) {
        ++own.counts.bound;
        return true;
    }
    const double energy = thal_energy(own, true);
    return !std::isnan(energy) && energy <= rules_.max_free_energy;
}

BindingGate::Counts BindingGate::counts() const {
    Counts total;
    for (const Worker &worker : workers_) {
        total.three_prime += worker.counts.three_prime;
        total.bound += worker.counts.bound;
        total.computed += worker.counts.computed;
        total.reused += worker.counts.reused;
    }
    return total;
}

} // namespace openprimer

namespace openprimer {

bool EnergyCache::find(const std::string &key, double &value) const {
    const Part &part = parts_[part_of(key)];
    const std::lock_guard<std::mutex> guard(part.lock);
    const auto found = part.values.find(key);
    if (found == part.values.end()) {
        return false;
    }
    value = found->second;
    return true;
}

bool EnergyCache::put(const std::string &key, double value) {
    Part &part = parts_[part_of(key)];
    const std::lock_guard<std::mutex> guard(part.lock);
    if (part.values.size() >= part_limit) {
        part.values.clear();
    }
    return part.values.emplace(key, value).second;
}

std::size_t EnergyCache::part_of(const std::string &key) {
    return std::hash<std::string>{}(key) % parts;
}

double BindingGate::thal_energy(Worker &own, bool counted) {
    double value = 0;
    if (cache_->find(own.key, value)) {
        if (counted) {
            ++own.counts.reused;
        }
        return value;
    }
    const std::optional<double> computed =
        binding_energy(own.primer, own.site, conditions_);
    value = computed ? *computed : std::numeric_limits<double>::quiet_NaN();
    // two threads may compute one energy; it is counted once, for the one
    // whose value is kept, so that the counts do not depend on the threads
    const bool added = cache_->put(own.key, value);
    if (counted) {
        ++(added ? own.counts.computed : own.counts.reused);
    }
    return value;
}

double BindingGate::simple_energy(Worker &own) const {
    if (const auto found = own.simple.find(own.key);
        found != own.simple.end()) {
        return found->second;
    }
    const double value = bound_energy(own.primer, own.site, conditions_);
    if (own.simple.size() >= max_known) {
        own.simple.clear();
    }
    own.simple.emplace(own.key, value);
    return value;
}

double BindingGate::energy(unsigned worker, const Match &match, double enough) {
    Worker &own = workers_.at(worker);
    const Primer &primer = primers_[match.primer];
    const std::size_t length = primer.length();
    const Template &target = (*templates_)[match.template_index];
    own.primer.resize(length);
    own.site.resize(length);
    for (std::size_t i = 0; i < length; ++i) {
        own.primer[i] = primer.at(i);
        own.site[i] = target.at(match.start + i);
    }
    own.key.assign(own.primer.begin(), own.primer.end());
    own.key.append(own.site.begin(), own.site.end());
    const double simple = simple_energy(own);
    if (simple <= enough) {
        return simple;
    }
    return thal_energy(own, false);
}

} // namespace openprimer
