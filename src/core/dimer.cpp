#include "core/dimer.hpp"

#include <algorithm>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>

#include "core/sequence.hpp"
#include "core/variants.hpp"

namespace openprimer {

namespace {

struct QueryHash {
    std::size_t operator()(const DimerQuery &query) const noexcept {
        const std::hash<std::string_view> hash;
        return (hash(query.first) * 1099511628211ULL) ^ hash(query.second);
    }
};

struct QueryEqual {
    bool operator()(const DimerQuery &a, const DimerQuery &b) const noexcept {
        return a.first == b.first && a.second == b.second;
    }
};

} // namespace

std::optional<Dimer> dimer(std::string_view first, std::string_view second,
                           const ThermoConditions &conditions, bool structure,
                           const StopSignal *stop, bool first_end) {
    if (first.empty() || second.empty()) {
        return std::nullopt;
    }
    const auto left = variants(base_masks(first, "primer"));
    const auto right = variants(base_masks(second, "primer"));
    if (!left || !right || first.size() > max_structure_length ||
        second.size() > max_structure_length ||
        left->size() * right->size() > max_dimer_variant_pairs) {
        return std::nullopt;
    }
    if (structure && first_end) {
        throw std::invalid_argument("no drawing of a structure with a fixed end");
    }
    const bool same = first == second && !first_end;
    const Alignment alignment =
        first_end ? Alignment::first_end : Alignment::any;
    constexpr double calories = 1000;
    Dimer result;
    for (std::size_t i = 0; i < left->size(); ++i) {
        // a primer with itself: the pair (j, i) is the pair (i, j)
        for (std::size_t j = same ? i : 0; j < right->size(); ++j) {
            if (stop != nullptr && stop->requested()) {
                return std::nullopt;
            }
            double energy = 0;
            std::string text;
            if (structure) {
                if (const auto found =
                        duplex_drawn((*left)[i], (*right)[j], conditions)) {
                    energy = found->structure.free_energy / calories;
                    text = found->text;
                }
            } else if (const auto plain = duplex((*left)[i], (*right)[j],
                                                 conditions, alignment)) {
                energy = plain->free_energy / calories;
            }
            if (energy < result.free_energy) {
                result.free_energy = energy;
                result.text = std::move(text);
            }
        }
    }
    return result;
}

std::vector<std::optional<Dimer>> dimers(std::span<const DimerQuery> queries,
                                         const ThermoConditions &conditions,
                                         bool structure, ThreadPool &pool,
                                         const Control &control,
                                         bool first_end) {
    std::unordered_map<DimerQuery, std::size_t, QueryHash, QueryEqual> known;
    std::vector<DimerQuery> distinct_queries;
    std::vector<std::size_t> first_query; // of every distinct query
    std::vector<std::size_t> which(queries.size());
    for (std::size_t i = 0; i < queries.size(); ++i) {
        DimerQuery key = queries[i];
        if (!structure && !first_end && key.second < key.first) {
            std::swap(key.first, key.second);
        }
        const auto added = known.emplace(key, distinct_queries.size());
        if (added.second) {
            distinct_queries.push_back(key);
            first_query.push_back(i);
        }
        which[i] = added.first->second;
    }
    std::vector<std::optional<Dimer>> distinct(distinct_queries.size());
    // a dimer takes about 0.1 ms, so small chunks balance well
    pool.parallel_for(
        distinct_queries.size(), 16,
        [&](const Chunk &chunk) {
            for (std::size_t i = chunk.begin;
                 i < chunk.end && !chunk.stop.requested(); ++i) {
                try {
                    distinct[i] = dimer(distinct_queries[i].first,
                                        distinct_queries[i].second, conditions,
                                        structure, &chunk.stop, first_end);
                } catch (const std::invalid_argument &problem) {
                    throw std::invalid_argument(
                        "query " + std::to_string(first_query[i] + 1) + ": " +
                        problem.what());
                }
            }
        },
        control);
    std::vector<std::optional<Dimer>> result(queries.size());
    for (std::size_t i = 0; i < queries.size(); ++i) {
        result[i] = distinct[which[i]];
    }
    return result;
}

} // namespace openprimer
