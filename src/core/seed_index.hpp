#ifndef OPENPRIMER_CORE_SEED_INDEX_HPP
#define OPENPRIMER_CORE_SEED_INDEX_HPP

// The search through an index of the templates. With at most k mismatches, one
// of k + 1 disjoint blocks of a primer matches exactly, and two of k + 2 do, so
// only the places where such blocks are found need to be looked at. Two blocks
// make longer keys that return far fewer places, but need many more tables, so
// they pay only for large sets of primers. Nothing is approximated: the matches
// are those of the scan.
//
// There is one table per shape of a key: one stretch of bases, or two at a
// fixed distance. It lists, for every key, the positions at which the templates
// read that key, whatever the offset of a block in a primer. A position with
// ambiguity codes is listed under every key it can read, or, if those are too
// many, in a list that every lookup goes through.

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "core/execution.hpp"
#include "core/search.hpp"

namespace openprimer {

// longer keys are not made; longer blocks are looked up by their first
// positions
constexpr std::size_t max_key_length = 8;
// beyond this many mismatches two exact blocks are not asked for: there would
// be too many pairs
constexpr std::size_t max_paired_mismatches = 7;

// which positions of a window make a key: the first `first`, and `second` more
// from `gap` on
struct KeyShape {
    std::uint8_t first = 0;
    std::uint8_t gap = 0;
    std::uint8_t second = 0; // 0: the key is one stretch
    [[nodiscard]] std::size_t length() const noexcept {
        return std::size_t{first} + second;
    }
    [[nodiscard]] std::size_t span() const noexcept {
        return second == 0 ? first : std::size_t{gap} + second;
    }
    // a number of its own for every shape of a primer's keys
    [[nodiscard]] std::size_t code() const noexcept {
        return first + ((max_key_length + 1) *
                        (second + ((max_key_length + 1) * std::size_t{gap})));
    }
};

// one key of a primer
struct SeedLookup {
    std::uint8_t offset = 0; // of the window in the primer
    KeyShape shape;
    std::uint64_t positions = 0; // the primer positions of the key
};

// the keys that find every match of a primer; they depend on its length only
struct SeedLayout {
    std::array<SeedLookup, max_primer_length> lookups{};
    std::size_t size = 0;
};

// how one primer is looked up; small, as there is one for every primer
struct SeedPlan {
    // the share of all positions that the lookups are expected to return
    double load = 0;
    std::uint8_t length = 0;  // of the primer
    std::uint8_t exact = 0;   // blocks without mismatch asked for; 0: no plan
    std::uint8_t lookups = 0; // per primer
    [[nodiscard]] bool usable() const noexcept { return exact != 0; }
};

// the keys of the primers of `length` with `exact` blocks, for a usable plan
SeedLayout seed_layout(std::size_t length, std::size_t max_mismatches,
                       std::size_t exact);

// A plan that asks for `exact` blocks, 1 or 2, of max_mismatches + exact to be
// without mismatch. Not usable if the primer is too short for the blocks or a
// key has too many variants, or, for 2, with more than max_paired_mismatches.
SeedPlan plan_seeds(const Primer &primer, const SearchRules &rules,
                    std::size_t exact = 1);

// Templates whose allowed regions read the same have the same sites, apart from
// where the regions lie, if sites must be within them. Only the first of such
// templates then has to be searched.
struct Repeats {
    // for the first of its kind: the others like it; empty if no two are alike
    std::vector<std::vector<std::uint32_t>> copies;
    std::vector<std::uint8_t> repeated; // 1: like one before; empty as copies
    [[nodiscard]] bool any() const noexcept { return !repeated.empty(); }
    [[nodiscard]] bool skipped(std::size_t t) const noexcept {
        return any() && repeated[t] != 0;
    }
};

// none unless the rules want sites within the allowed regions
Repeats find_repeats(const TemplateSet &templates, const SearchRules &rules);

// Replaces the plans of the primers in `indexed` by ones with two exact blocks
// where that saves more verification than the further tables cost to build, and
// those tables fit into memory.
void pair_blocks(std::span<const Primer> primers,
                 std::span<const std::uint32_t> indexed,
                 const TemplateSet &templates, const Repeats &repeats,
                 std::size_t max_length, const SearchRules &rules,
                 std::span<SeedPlan> plans, ThreadPool &pool,
                 const Control &control = {});

class SeedIndex {
public:
    // tables for the key shapes of the plans, over the positions that primers
    // of up to max_length can occupy under the rules; templates that repeat
    // another one are left out
    SeedIndex(const TemplateSet &templates, std::span<const SeedPlan> plans,
              std::size_t max_length, const SearchRules &rules,
              ThreadPool &pool, const Control &control = {},
              const Repeats *repeats = nullptr);

    // all matches of a primer with a usable plan among those given above,
    // ordered by template and start; `matches` is replaced. `portable` keeps
    // to the baseline instructions of the build even if the processor has
    // faster ones; the matches are the same.
    void find(const Primer &primer, const SeedPlan &plan,
              std::uint32_t primer_index, std::vector<Match> &matches,
              bool portable = false) const;

private:
    struct Table {
        std::vector<std::uint32_t> first; // per key, into places
        std::vector<std::uint32_t> places;
        std::vector<std::uint32_t> always;
        std::vector<std::uint64_t> in_always; // one bit per address
    };

    // a primer as the verification reads it
    struct Sought {
        const Primer &primer;
        std::array<std::uint64_t, base_count> planes;
        std::uint64_t positions; // one bit for each of the primer
        std::uint64_t required;  // those that must match
    };

    // fills tables_, one for each of the shapes
    void build(std::span<const KeyShape> shapes, std::size_t max_length,
               ThreadPool &pool, const Control &control);
    [[nodiscard]] const Table &table_of(KeyShape shape) const {
        return tables_[numbers_[shape.code()]];
    }
    // goes through the lookups of a plan and verifies what they return; the
    // second is the first compiled for the BMI2 shifts and the population count
    void look_up(const Sought &sought, const SeedLayout &layout,
                 std::uint32_t primer_index, std::vector<Match> &matches) const;
    void look_up_bmi2(const Sought &sought, const SeedLayout &layout,
                      std::uint32_t primer_index,
                      std::vector<Match> &matches) const;
    void verify(const Sought &sought, const SeedLayout &layout,
                std::size_t number, std::int64_t key, std::uint32_t address,
                std::uint32_t primer_index, std::vector<Match> &matches) const;

    const TemplateSet &templates_;
    const Repeats *repeats_;
    SearchRules rules_;
    // Places are bit addresses of the templates' planes (TemplateSet::address).
    std::array<const std::uint64_t *, base_count> planes_{};
    std::vector<std::uint32_t> owner_; // template of each word
    std::vector<Table> tables_;
    std::vector<std::uint16_t> numbers_; // of the table of a KeyShape::code()
    // the length and block count of the plans that the tables were built for
    std::array<std::array<bool, max_primer_length + 1>, 3> planned_{};
};

} // namespace openprimer

#endif
