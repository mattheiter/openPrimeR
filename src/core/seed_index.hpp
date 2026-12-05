#ifndef OPENPRIMER_CORE_SEED_INDEX_HPP
#define OPENPRIMER_CORE_SEED_INDEX_HPP

// The search through an index of the templates. With at most k mismatches, one
// of k + 1 disjoint blocks of a primer matches exactly, so only the places
// where a block is found need to be looked at. Nothing is approximated: the
// matches are those of the scan.
//
// There is one table per key length. It lists, for every key, the positions at
// which the templates read that key, whatever the offset of a block in a
// primer. A position with ambiguity codes is listed under every key it can
// read, or, if those are too many, in a list that every lookup goes through.

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "core/execution.hpp"
#include "core/search.hpp"

namespace openprimer {

// longer blocks are looked up by their first positions
constexpr std::size_t max_key_length = 8;

// the lookups that find every match of one primer
struct SeedPlan {
    struct Block {
        std::uint8_t offset = 0;         // in the primer
        std::uint8_t length = 0;         // of the key
        std::uint64_t positions = 0;     // the primer positions of the key
        std::vector<std::uint32_t> keys; // one per variant of the primer
    };
    std::vector<Block> blocks;
    // the share of all positions that the lookups are expected to return
    double load = 0;
    [[nodiscard]] bool usable() const noexcept { return !blocks.empty(); }
};

// Not usable if the primer is too short for max_mismatches + 1 blocks or one of
// its blocks has too many variants.
SeedPlan plan_seeds(const Primer &primer, const SearchRules &rules);

class SeedIndex {
public:
    // tables for the key lengths of the plans, over the positions that primers
    // of up to max_length can occupy under the rules
    SeedIndex(const TemplateSet &templates, std::span<const SeedPlan> plans,
              std::size_t max_length, const SearchRules &rules,
              ThreadPool &pool, const Control &control = {});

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
        [[nodiscard]] bool built() const noexcept { return !first.empty(); }
    };

    // a primer as the verification reads it
    struct Sought {
        const Primer &primer;
        std::array<std::uint64_t, base_count> planes;
        std::uint64_t positions; // one bit for each of the primer
        std::uint64_t required;  // those that must match
    };

    void build(std::size_t key_length, std::size_t max_length, ThreadPool &pool,
               const Control &control);
    // goes through the lookups of a plan and verifies what they return; the
    // second is the first compiled for the BMI2 shifts and the population count
    void look_up(const Sought &sought, const SeedPlan &plan,
                 std::uint32_t primer_index, std::vector<Match> &matches) const;
    void look_up_bmi2(const Sought &sought, const SeedPlan &plan,
                      std::uint32_t primer_index,
                      std::vector<Match> &matches) const;
    void verify(const Sought &sought, const SeedPlan &plan,
                std::size_t block_number, std::int64_t key,
                std::uint32_t address, std::uint32_t primer_index,
                std::vector<Match> &matches) const;

    const TemplateSet &templates_;
    SearchRules rules_;
    // Places are bit addresses of the templates' planes (TemplateSet::address).
    std::array<const std::uint64_t *, base_count> planes_{};
    std::vector<std::uint32_t> owner_; // template of each word
    std::array<Table, max_key_length + 1> tables_;
};

} // namespace openprimer

#endif
