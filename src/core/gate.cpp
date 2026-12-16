#include "core/gate.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <optional>
#include <string>

#include "core/duplex_energy.hpp"
#include "core/matching.hpp"

extern "C" {
// thal's table of the stacks next to a single mismatch (thal_internal.h)
extern double stackint2Entropies[5][5][5][5];
extern double stackint2Enthalpies[5][5][5][5];
}

namespace openprimer {

namespace {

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
    const double temperature = conditions.temperature;
    const auto free_energy = [temperature](double enthalpy, double entropy) {
        return enthalpy - (temperature * entropy / 1000);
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
    cutoffs_.reserve(primers.size());
    required_.reserve(primers.size());
    for (const Primer &primer : primers) {
        required_.push_back(
            required_positions(rules.required_3prime, primer.length()));
        cutoffs_.push_back(rules.max_free_energy -
                           (rules.per_variant * std::log(variant_count(primer))));
    }
}

double variant_count(const Primer &primer) {
    double count = 1;
    for (std::size_t i = 0; i < primer.length(); ++i) {
        count *= std::popcount(static_cast<unsigned>(primer.at(i)));
    }
    return count;
}

bool BindingGate::passes(unsigned worker, const Match &match) {
    Worker &own = workers_.at(worker);
    const Primer &primer = primers_[match.primer];
    if ((match.mismatches & required_[match.primer]) != 0) {
        ++own.counts.three_prime;
        return false;
    }
    const Template &target = (*templates_)[match.template_index];
    const double limit = cutoffs_[match.primer];
    if (simple_energy(own, primer, target, match) <= limit) {
        ++own.counts.bound;
        return true;
    }
    fill_bases(own, primer, target, match);
    const double energy = thal_energy(own, true);
    return !std::isnan(energy) && energy <= limit;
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

const double *BindingGate::SimpleCache::find(const Key &key) const {
    if (table_.empty()) {
        return nullptr;
    }
    const std::size_t mask = table_.size() - 1;
    for (std::size_t at = hash(key) & mask; table_[at].used;
         at = (at + 1) & mask) {
        if (table_[at].key == key) {
            return &table_[at].value;
        }
    }
    return nullptr;
}

void BindingGate::SimpleCache::grow() {
    std::vector<Slot> old;
    old.swap(table_);
    table_.assign(old.empty() ? first_slots : old.size() * 2, Slot{});
    const std::size_t mask = table_.size() - 1;
    for (const Slot &slot : old) {
        if (slot.used) {
            std::size_t at = hash(slot.key) & mask;
            while (table_[at].used) {
                at = (at + 1) & mask;
            }
            table_[at] = slot;
        }
    }
}

void BindingGate::SimpleCache::put(const Key &key, double value) {
    if (count_ >= limit) {
        table_.clear();
        count_ = 0;
    }
    if (table_.empty() || (count_ + 1) * 2 > table_.size()) {
        grow();
    }
    const std::size_t mask = table_.size() - 1;
    std::size_t at = hash(key) & mask;
    while (table_[at].used) {
        if (table_[at].key == key) {
            table_[at].value = value;
            return;
        }
        at = (at + 1) & mask;
    }
    table_[at] = Slot{key, value, true};
    ++count_;
}

std::size_t BindingGate::SimpleCache::hash(const Key &key) noexcept {
    std::uint64_t h = key.length;
    for (const std::uint32_t word : key.planes) {
        h = (h ^ word) * 0x9E3779B97F4A7C15ULL;
        h ^= h >> 29U;
    }
    return static_cast<std::size_t>(h);
}

void BindingGate::fill_bases(Worker &own, const Primer &primer,
                             const Template &target,
                             const Match &match) const {
    const std::size_t length = primer.length();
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
}

double BindingGate::simple_energy(Worker &own, const Primer &primer,
                                  const Template &target,
                                  const Match &match) const {
    const std::size_t length = primer.length();
    if (length > SimpleCache::longest) {
        fill_bases(own, primer, target, match);
        return bound_energy(own.primer, own.site, conditions_);
    }
    const std::uint64_t within = (std::uint64_t{1} << length) - 1;
    SimpleCache::Key key;
    key.length = static_cast<std::uint32_t>(length);
    for (std::size_t base = 0; base < base_count; ++base) {
        key.planes[base] = static_cast<std::uint32_t>(primer.plane(base) & within);
        key.planes[base_count + base] = static_cast<std::uint32_t>(
            target.window(base, match.start) & within);
    }
    if (const double *found = own.simple.find(key); found != nullptr) {
        return *found;
    }
    fill_bases(own, primer, target, match);
    const double value = bound_energy(own.primer, own.site, conditions_);
    own.simple.put(key, value);
    return value;
}

double BindingGate::energy(unsigned worker, const Match &match, double enough) {
    Worker &own = workers_.at(worker);
    const Primer &primer = primers_[match.primer];
    const Template &target = (*templates_)[match.template_index];
    const double simple = simple_energy(own, primer, target, match);
    if (simple <= enough) {
        return simple;
    }
    fill_bases(own, primer, target, match);
    const double thal = thal_energy(own, false);
    // without an energy of thal's (too many variants), the simple structure
    // still decides, as in passes()
    return std::isnan(thal) ? (std::isfinite(simple) ? simple : thal)
                            : std::min(thal, simple);
}

std::vector<double> gate_energies(std::span<const BindingPair> pairs,
                                  const ThermoConditions &conditions,
                                  ThreadPool &pool, const Control &control) {
    std::vector<double> energies =
        binding_energies(pairs, conditions, pool, control);
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        const std::string number = std::to_string(i + 1);
        const double simple =
            bound_energy(base_masks(pairs[i].primer, "primer " + number),
                         base_masks(pairs[i].site, "site " + number),
                         conditions);
        if (std::isnan(energies[i])) {
            if (std::isfinite(simple)) {
                energies[i] = simple;
            }
        } else {
            energies[i] = std::min(energies[i], simple);
        }
    }
    return energies;
}

} // namespace openprimer
