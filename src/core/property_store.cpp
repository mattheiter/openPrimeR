#include "core/property_store.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>

#include "core/dimer.hpp"
#include "core/hairpin.hpp"
#include "core/melting.hpp"
#include "core/string_properties.hpp"

namespace openprimer {

namespace {

constexpr double none = std::numeric_limits<double>::quiet_NaN();

constexpr std::string_view names[property_count] = {
    "length",     "gc_clamp",         "gc_ratio",        "runs",
    "repeats",    "melting_lowest",   "melting_highest", "hairpin",
    "self_dimer", "melting_enthalpy", "melting_entropy"};

bool is_string_property(Property property) noexcept {
    return static_cast<std::size_t>(property) <=
           static_cast<std::size_t>(Property::repeats);
}

bool is_melting(Property property) noexcept {
    return property == Property::melting_lowest ||
           property == Property::melting_highest ||
           property == Property::melting_enthalpy ||
           property == Property::melting_entropy;
}

// The conditions that decide the value of a property, as text.
std::string key_of(Property property, const ThermoConditions &c) {
    if (!depends_on_conditions(property)) {
        return {};
    }
    char text[160];
    // the melting temperature does not depend on the temperature
    const double temperature = is_melting(property) ? 0 : c.temperature;
    // a hairpin is one strand: the oligonucleotide concentration does not
    // enter, and a change of it must not compute the hairpins again
    const double oligo = property == Property::hairpin ? 0 : c.oligo;
    std::snprintf(text, sizeof text,
                  "mono=%.9g div=%.9g dntp=%.9g oligo=%.9g T=%.9g",
                  c.monovalent, c.divalent, c.dntp, oligo, temperature);
    return text;
}

} // namespace

std::string_view property_name(Property property) noexcept {
    return names[static_cast<std::size_t>(property)];
}

Property property_from_name(std::string_view name) {
    for (std::size_t i = 0; i < property_count; ++i) {
        if (names[i] == name) {
            return static_cast<Property>(i);
        }
    }
    throw std::invalid_argument("unknown property: " + std::string(name));
}

bool depends_on_conditions(Property property) noexcept {
    return !is_string_property(property);
}

PropertyStore::PropertyStore(std::vector<std::string> sequences) {
    row_.reserve(sequences.size());
    for (std::string &s : sequences) {
        append(std::move(s), false);
    }
}

std::size_t PropertyStore::append(std::string sequence, bool reuse) {
    const auto [at, fresh] = index_.try_emplace(sequence, sequence_.size());
    if (fresh) {
        sequence_.push_back(std::move(sequence));
        first_row_.push_back(row_.size());
    } else if (reuse) {
        return first_row_[at->second];
    }
    row_.push_back(at->second);
    return row_.size() - 1;
}

std::vector<std::size_t>
PropertyStore::add(std::vector<std::string> sequences) {
    std::vector<std::size_t> rows;
    rows.reserve(sequences.size());
    for (std::string &s : sequences) {
        rows.push_back(append(std::move(s), true));
    }
    return rows;
}

// Columns made before sequences were added get room for them.
void PropertyStore::grow() {
    for (auto &entry : columns_) {
        entry.second.value.resize(sequence_.size(), none);
        entry.second.done.resize(sequence_.size(), 0);
    }
}

PropertyStore::Column &PropertyStore::column(Property property,
                                             const std::string &conditions) {
    auto [at, fresh] = columns_.try_emplace(Key{property, conditions});
    if (fresh) {
        at->second.value.assign(sequence_.size(), none);
        at->second.done.assign(sequence_.size(), 0);
    }
    return at->second;
}

void PropertyStore::compute(Property property, const ThermoConditions &c,
                            std::span<const std::size_t> missing,
                            ThreadPool &pool, const Control &control) {
    // the columns that this computation fills as well
    std::vector<Column *> filled;
    std::vector<std::vector<double>> found;
    std::vector<Property> filled_properties;
    if (is_string_property(property)) {
        for (std::size_t p = 0;
             p <= static_cast<std::size_t>(Property::repeats); ++p) {
            filled_properties.push_back(static_cast<Property>(p));
        }
    } else if (is_melting(property)) {
        filled_properties = {
            Property::melting_lowest, Property::melting_highest,
            Property::melting_enthalpy, Property::melting_entropy};
    } else {
        filled_properties = {property};
    }
    for (const Property p : filled_properties) {
        filled.push_back(&column(p, key_of(p, c)));
        found.emplace_back(missing.size(), none);
    }
    std::vector<std::string_view> views(missing.size());
    for (std::size_t i = 0; i < missing.size(); ++i) {
        views[i] = sequence_[missing[i]];
    }
    if (is_string_property(property)) {
        pool.parallel_for(
            missing.size(), 256,
            [&](const Chunk &chunk) {
                for (std::size_t i = chunk.begin; i < chunk.end; ++i) {
                    const StringProperties s =
                        string_properties(views[i], views[i]);
                    found[0][i] = static_cast<double>(s.length);
                    found[1][i] = static_cast<double>(s.gc_clamp);
                    found[2][i] = s.gc_ratio;
                    found[3][i] = static_cast<double>(s.runs);
                    found[4][i] = static_cast<double>(s.repeats);
                }
            },
            control);
    } else if (is_melting(property)) {
        const auto result = melting_temperatures(views, c, pool, control);
        for (std::size_t i = 0; i < result.size(); ++i) {
            if (const auto &one = result[i]; one.has_value()) {
                found[0][i] = one.value().lowest;
                found[1][i] = one.value().highest;
                found[2][i] = one.value().enthalpy;
                found[3][i] = one.value().entropy;
            }
        }
    } else if (property == Property::hairpin) {
        std::vector<HairpinQuery> queries(missing.size());
        for (std::size_t i = 0; i < queries.size(); ++i) {
            queries[i] = {views[i], c.temperature};
        }
        const auto result = primer_hairpins(queries, c, false, pool, control);
        for (std::size_t i = 0; i < result.size(); ++i) {
            if (const auto &one = result[i]; one.has_value()) {
                found[0][i] = one.value().free_energy;
            }
        }
    } else {
        std::vector<DimerQuery> queries(missing.size());
        for (std::size_t i = 0; i < queries.size(); ++i) {
            queries[i] = {views[i], views[i]};
        }
        const auto result = dimers(queries, c, false, pool, control);
        for (std::size_t i = 0; i < result.size(); ++i) {
            if (const auto &one = result[i]; one.has_value()) {
                found[0][i] = one.value().free_energy;
            }
        }
    }
    for (std::size_t k = 0; k < filled.size(); ++k) {
        std::size_t added = 0;
        for (std::size_t i = 0; i < missing.size(); ++i) {
            if (!filled[k]->done[missing[i]]) {
                filled[k]->value[missing[i]] = found[k][i];
                filled[k]->done[missing[i]] = 1;
                ++added;
            }
        }
        filled[k]->computed += added;
        computations_[static_cast<std::size_t>(filled_properties[k])] += added;
    }
}

std::vector<double> PropertyStore::values(Property property,
                                          const ThermoConditions &conditions,
                                          std::span<const std::size_t> rows,
                                          ThreadPool &pool,
                                          const Control &control) {
    grow();
    const std::string conditions_key = key_of(property, conditions);
    Column &own = column(property, conditions_key);
    std::vector<std::size_t> missing;
    std::vector<std::uint8_t> asked(sequence_.size(), 0);
    for (const std::size_t row : rows) {
        const std::size_t at = row_.at(row);
        if (!own.done[at] && !asked[at]) {
            asked[at] = 1;
            missing.push_back(at);
        }
    }
    if (!missing.empty()) {
        compute(property, conditions, missing, pool, control);
    }
    // the column may have moved: a map keeps it where it is, but look it up
    const Column &done = columns_.at(Key{property, conditions_key});
    std::vector<double> result(rows.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        result[i] = done.value[row_[rows[i]]];
    }
    return result;
}

std::vector<double> PropertyStore::values(Property property,
                                          const ThermoConditions &conditions,
                                          ThreadPool &pool,
                                          const Control &control) {
    std::vector<std::size_t> rows(row_.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        rows[i] = i;
    }
    return values(property, conditions, rows, pool, control);
}

std::vector<ColumnInfo> PropertyStore::columns() const {
    std::vector<ColumnInfo> info;
    info.reserve(columns_.size());
    for (const auto &[key, column] : columns_) {
        info.push_back(
            {key.first, key.second, column.computed,
             column.value.size() * sizeof(double) + column.done.size()});
    }
    return info;
}

std::size_t PropertyStore::memory() const noexcept {
    std::size_t bytes = row_.size() * sizeof(std::size_t);
    for (const std::string &s : sequence_) {
        // the string is held twice, as the sequence and as the key of the
        // index, which also has a node for it
        constexpr std::size_t node = 4 * sizeof(void *);
        bytes += 2 * (sizeof(std::string) + s.capacity()) + node;
    }
    for (const auto &entry : columns_) {
        bytes += entry.second.value.size() * sizeof(double) +
                 entry.second.done.size();
    }
    return bytes;
}

} // namespace openprimer
