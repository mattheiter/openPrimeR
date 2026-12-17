#ifndef OPENPRIMER_CORE_GATE_HPP
#define OPENPRIMER_CORE_GATE_HPP

// Whether a primer binds a site: the positions required at its 3' end match,
// and its free energy at the temperature of the conditions is at most the
// cutoff of the primer.
//
// Most sites that pass do so by a wide margin. For them the energy of a simple
// structure is summed from thal's parameters: runs of two or more paired
// positions, separated by single mismatches. Every such structure is among
// those thal chooses the strongest of, so its energy is never below thal's:
// where it passes, thal passes too, and thal is not called. The decisions are
// those of binding_energy(), unless there are too many variants or too long
// strands for it, which this sum does not mind.

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <span>
#include <string>
#include <unordered_map>
#include <vector>

#include "core/coverage.hpp"
#include "core/duplex_energy.hpp"
#include "core/execution.hpp"
#include "core/search.hpp"
#include "core/thermo.hpp"

namespace openprimer {

struct GateRules {
    // kcal/mol at the temperature of the conditions, for a primer of one
    // variant
    double max_free_energy = -9;
    // A degenerate primer is a mixture, so each of its variants has a share of
    // the primer: the cutoff of a primer with v variants is lower by
    // per_variant * ln(v) kcal/mol. 0 leaves the cutoff the same for all.
    double per_variant = 0;
    // bit j: the position j bases from the 3' end must match, as in SearchRules
    std::uint64_t required_3prime = 1;
};

// The free energy at the temperature of the conditions, in kcal/mol, of the
// strongest such structure of a primer on a site of the same length (as in
// BindingPair), with the parameters and salt correction of thal and without
// the stabilization of unpaired ends; infinity if there is none.
double bound_energy(std::span<const BaseMask> primer,
                    std::span<const BaseMask> site,
                    const ThermoConditions &conditions);

// The gate for the sites of a search. It keeps the energies it had to compute,
// so that equal pairs of primer and site are computed once by each worker.
// The energies of thal by the bases of a primer and a site (the key is those
// of the primer followed by those of the site), shared by the threads and by
// the gates of one set of conditions. NaN stands for "no energy". Entries are
// dropped when a part of the cache is full, which only costs time.
class EnergyCache {
public:
    // true if the value was new
    bool put(const std::string &key, double value);
    [[nodiscard]] bool find(const std::string &key, double &value) const;

private:
    static constexpr std::size_t parts = 64;
    static constexpr std::size_t part_limit = std::size_t{1} << 14U;
    struct Part {
        mutable std::mutex lock;
        std::unordered_map<std::string, double> values;
    };
    [[nodiscard]] static std::size_t part_of(const std::string &key);
    std::array<Part, parts> parts_;
};

// The free energy of a primer on a site at the temperature of the conditions:
// the stronger of the structure that thal chooses (at 37 C) and the strongest
// simple structure (see above), which the gate also uses. NaN where thal has
// none. Equal pairs are computed once.
std::vector<double> gate_energies(std::span<const BindingPair> pairs,
                                  const ThermoConditions &conditions,
                                  ThreadPool &pool, const Control &control = {});

// The number of variants of a primer (its degeneracy).
[[nodiscard]] double variant_count(const Primer &primer);

class BindingGate {
public:
    // `primers` and `templates` are those of the search and must outlive the
    // gate; `workers` is the size of its pool. The energies are those at the
    // temperature of the conditions.
    BindingGate(std::span<const Primer> primers, const TemplateSet &templates,
                const ThermoConditions &conditions, const GateRules &rules,
                unsigned workers, std::shared_ptr<EnergyCache> cache = nullptr);

    // called from the threads of the pool, never two at once with one worker
    bool passes(unsigned worker, const Match &match);

    // The cutoff of a primer of the search, in kcal/mol.
    [[nodiscard]] double cutoff(std::size_t primer) const {
        return cutoffs_.at(primer);
    }

    // The free energy of the site, for a quality weight: the energy of the
    // simple structure if that is at or below `enough`, otherwise the stronger
    // of that and thal's. NaN if there is none. Same threads and rules as
    // passes().
    double energy(unsigned worker, const Match &match, double enough);

    // a filter that refers to this gate
    [[nodiscard]] SiteFilter filter() {
        return [this](unsigned worker, const Match &match) {
            return passes(worker, match);
        };
    }

    // how the matches were decided
    struct Counts {
        std::uint64_t three_prime = 0; // rejected for the 3' end
        std::uint64_t bound = 0;       // passed by the simple structure
        std::uint64_t computed = 0;    // energies computed by thal
        std::uint64_t reused = 0;      // taken from those computed before
        bool operator==(const Counts &) const = default;
    };
    // not while a search runs
    [[nodiscard]] Counts counts() const;

private:
    // The energies of simple structures by the bases of a primer and a site,
    // for primers of up to 31 bases: the key is the bit planes of both, so a
    // lookup needs no sequence to be built. Open addressing; emptied when it
    // holds `limit` entries, which only costs time.
    class SimpleCache {
    public:
        static constexpr std::size_t longest = 31;
        struct Key {
            std::array<std::uint32_t, 2 * base_count> planes{};
            std::uint32_t length = 0;
            bool operator==(const Key &) const = default;
        };
        // null if the key is not there
        [[nodiscard]] const double *find(const Key &key) const;
        void put(const Key &key, double value);

    private:
        struct Slot {
            Key key;
            double value = 0;
            bool used = false;
        };
        // starts small (a gate for one primer needs few entries) and doubles
        // when half full
        static constexpr std::size_t first_slots = 256;
        static constexpr std::size_t limit = std::size_t{1} << 18U;
        [[nodiscard]] static std::size_t hash(const Key &key) noexcept;
        void grow();
        std::vector<Slot> table_;
        std::size_t count_ = 0;
    };

    struct Worker {
        // the energy of the simple structure, by the bases of the primer and
        // the site: many sites of one primer have the same bases
        SimpleCache simple;
        std::vector<BaseMask> primer;
        std::vector<BaseMask> site;
        std::string key;
        Counts counts;
    };

    // The energy of the simple structure of a primer on the site of a match,
    // from the cache when the bases were seen before. `own` holds the bases
    // afterwards only if they had to be looked at (see fill_bases).
    double simple_energy(Worker &own, const Primer &primer,
                         const Template &target, const Match &match) const;
    // the bases of the primer and the site, and the key of thal's cache
    void fill_bases(Worker &own, const Primer &primer, const Template &target,
                    const Match &match) const;
    // thal's energy of the bases in `own`, NaN if there is none
    double thal_energy(Worker &own, bool counted);

    std::span<const Primer> primers_;
    const TemplateSet *templates_;
    ThermoConditions conditions_;
    GateRules rules_;
    std::vector<double> cutoffs_; // of the primers
    // of the primers: the positions that must match, as required_positions()
    std::vector<std::uint64_t> required_;
    std::shared_ptr<EnergyCache> cache_;
    std::vector<Worker> workers_;
};

} // namespace openprimer

#endif
