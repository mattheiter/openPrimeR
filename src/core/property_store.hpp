#ifndef OPENPRIMER_CORE_PROPERTY_STORE_HPP
#define OPENPRIMER_CORE_PROPERTY_STORE_HPP

// A columnar store of the properties of primers (ticket E5-01).
//
// Every value is computed at most once: a column holds the values of one
// property under one set of conditions, with a flag for each value that is
// computed. Identical sequences share their values. A property that depends on
// the conditions (salt, concentrations, temperature) has one column for each
// set of conditions it was asked for, so changing a range or a weight never
// recomputes anything, and changing the conditions only computes what is new.
//
// Forward and reverse primers are treated alike: sequences are read from 5' to
// 3'. A value that does not exist (a primer too long for the model, too many
// variants) is stored as NaN and counts as computed.

#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include "core/execution.hpp"
#include "core/thermo.hpp"

namespace openprimer {

enum class Property : std::uint8_t {
    length,
    gc_clamp,
    gc_ratio,
    runs,
    repeats,
    melting_lowest,
    melting_highest,
    hairpin,    // free energy of the most stable hairpin, at the temperature
    self_dimer, // free energy of the most stable self dimer
    melting_enthalpy, // cal/mol, of the variant with the lowest temperature
    melting_entropy   // cal/(mol K), NaN for very long primers
};

constexpr std::size_t property_count = 11;

// the name used by the R layer
std::string_view property_name(Property property) noexcept;

// throws std::invalid_argument for an unknown name
Property property_from_name(std::string_view name);

// whether the value depends on the conditions of the PCR
bool depends_on_conditions(Property property) noexcept;

struct ColumnInfo {
    Property property;
    // the conditions the column holds values for; empty if there are none
    std::string conditions;
    std::size_t computed = 0; // values that are there
    std::size_t bytes = 0;
};

class PropertyStore {
public:
    // one row for each sequence, in the order given; sequences are IUPAC
    // codes, 5' to 3'
    explicit PropertyStore(std::vector<std::string> sequences);

    // Adds sequences that are not in the store yet, and returns the row of each
    // sequence: the first row it has, or a new one. What is computed stays.
    std::vector<std::size_t> add(std::vector<std::string> sequences);

    [[nodiscard]] std::size_t size() const noexcept { return row_.size(); }
    [[nodiscard]] std::size_t distinct() const noexcept {
        return sequence_.size();
    }
    [[nodiscard]] const std::string &sequence(std::size_t row) const {
        return sequence_.at(row_.at(row));
    }

    // The values of a property for the rows, in the order of the rows. What is
    // missing is computed, once for each distinct sequence, on the pool. The
    // conditions of the PCR are used only by the properties that depend on
    // them, and so is the temperature (K).
    // Throws std::out_of_range for a row that does not exist and
    // std::invalid_argument for symbols that are no IUPAC codes.
    std::vector<double> values(Property property,
                               const ThermoConditions &conditions,
                               std::span<const std::size_t> rows,
                               ThreadPool &pool, const Control &control = {});

    // all rows
    std::vector<double> values(Property property,
                               const ThermoConditions &conditions,
                               ThreadPool &pool, const Control &control = {});

    // how many values of a property were computed in all, over all conditions
    [[nodiscard]] std::size_t computations(Property property) const noexcept {
        return computations_[static_cast<std::size_t>(property)];
    }

    [[nodiscard]] std::vector<ColumnInfo> columns() const;

    // memory of the columns and of the sequences, in bytes
    [[nodiscard]] std::size_t memory() const noexcept;

private:
    struct Column {
        std::vector<double> value;
        std::vector<std::uint8_t> done;
        std::size_t computed = 0;
    };
    using Key = std::pair<Property, std::string>;

    Column &column(Property property, const std::string &conditions);
    // the columns that a computation fills for these conditions
    void compute(Property property, const ThermoConditions &conditions,
                 std::span<const std::size_t> missing, ThreadPool &pool,
                 const Control &control);

    std::size_t append(std::string sequence, bool reuse);
    void grow();

    std::vector<std::string> sequence_;
    std::vector<std::size_t> row_;
    std::vector<std::size_t> first_row_;
    std::unordered_map<std::string, std::size_t> index_;
    std::map<Key, Column> columns_;
    std::size_t computations_[property_count] = {};
};

} // namespace openprimer

#endif
