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
#include <string_view>
#include <vector>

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
    if (strand.find_first_not_of("ACGTNacgtn") != std::string_view::npos) {
        throw std::invalid_argument("strands consist of A, C, G, T and N: " +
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
    if (conditions.max_loop < 2 || conditions.max_loop > 30) {
        throw std::invalid_argument("the longest loop must be 2 to 30 bases");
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
                             thal_alignment_type type,
                             std::string *drawing = nullptr) {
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
    arguments.maxLoop = conditions.max_loop;
    arguments.dimer = type == thal_hairpin ? 0 : 1;
    thal_results result{};
    // thal reports ENOMEM through errno: do not read an old value
    errno = 0;
    // thal leaves the energy alone where it finds no structure
    result.dg = std::numeric_limits<double>::quiet_NaN();
    const auto bytes = [](const std::string &strand) {
        return reinterpret_cast<const unsigned char *>(strand.c_str());
    };
    thal(bytes(first), bytes(second), &arguments,
         drawing != nullptr ? THL_STRUCT : THL_FAST, &result);
    const int error = errno;
    if (drawing != nullptr && result.sec_struct != nullptr) {
        *drawing = result.sec_struct;
    }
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

// thal draws a hairpin as text, with the lines separated by a backslash and n:
//   5' GGGGCCCCAAU+2510
//      ||||||||  U+2502
//   3' CCCCGGGGAAU+2518
// The first strand is read from left to right, the last bases of the sequence
// from the left on the lower line, and a bar joins paired bases. Empty if the
// drawing is not as expected.
std::string dot_bracket(const std::string &drawing, const std::string &strand) {
    std::vector<std::string> lines;
    std::string line;
    for (std::size_t i = 0; i < drawing.size(); ++i) {
        if (drawing[i] == '\n' ||
            (drawing[i] == '\\' && i + 1 < drawing.size() &&
             drawing[i + 1] == 'n')) {
            lines.push_back(line);
            line.clear();
            i += drawing[i] == '\\' ? 1 : 0;
        } else {
            line += drawing[i];
        }
    }
    lines.push_back(line);
    const auto bases = [](const std::string &text, std::size_t from) {
        // the column of every base, which are the letters from `from`
        std::vector<std::size_t> columns;
        for (std::size_t c = from; c < text.size(); ++c) {
            if (std::string_view("ACGT").find(text[c]) !=
                std::string_view::npos) {
                columns.push_back(c);
            } else if (text[c] != ' ' && text[c] != '-') { // '-': a gap
                break;
            }
        }
        return columns;
    };
    std::vector<std::size_t> top;
    std::vector<std::size_t> bottom;
    std::string bar;
    for (const std::string &text : lines) {
        const std::size_t five = text.find("5' ");
        const std::size_t three = text.find("3' ");
        if (five != std::string::npos && top.empty()) {
            top = bases(text, five + 3);
        } else if (three != std::string::npos && bottom.empty()) {
            bottom = bases(text, three + 3);
        } else if (text.find('|') != std::string::npos && bar.empty()) {
            bar = text;
        }
    }
    const std::size_t n = strand.size();
    if (top.empty() || bottom.empty() || top.size() + bottom.size() > n) {
        return {};
    }
    const auto ordinal = [](const std::vector<std::size_t> &columns,
                            std::size_t column) {
        const auto found = std::find(columns.begin(), columns.end(), column);
        return found == columns.end()
                   ? columns.size()
                   : static_cast<std::size_t>(found - columns.begin());
    };
    const auto complement = [](char a, char b) {
        return (a == 'A' && b == 'T') || (a == 'T' && b == 'A') ||
               (a == 'C' && b == 'G') || (a == 'G' && b == 'C');
    };
    std::string result(n, '.');
    for (std::size_t column = 0; column < bar.size(); ++column) {
        if (bar[column] != '|') {
            continue;
        }
        const std::size_t up = ordinal(top, column);
        const std::size_t down = ordinal(bottom, column);
        if (up >= top.size() || down >= bottom.size()) {
            return {};
        }
        const std::size_t other = n - 1 - down;
        if (up >= other || !complement(strand[up], strand[other])) {
            return {};
        }
        result[up] = '(';
        result[other] = ')';
    }
    return result;
}

// The three lines of thal's drawing of a duplex, without its header and the
// labels of the ends: the first strand, the bars of the pairs, the second
// strand (read from its 3' end), aligned by spaces. Empty if the drawing has
// another shape.
std::string dimer_text(const std::string &drawing) {
    std::vector<std::string> lines;
    std::string line;
    for (std::size_t i = 0; i < drawing.size(); ++i) {
        if (drawing[i] == '\n' ||
            (drawing[i] == '\\' && i + 1 < drawing.size() &&
             drawing[i + 1] == 'n')) {
            lines.push_back(line);
            line.clear();
            i += drawing[i] == '\\' ? 1 : 0;
        } else {
            line += drawing[i];
        }
    }
    if (!line.empty()) {
        lines.push_back(line);
    }
    // header, first strand, bars, second strand
    if (lines.size() < 4) {
        return {};
    }
    std::string top = lines[1];
    std::string bars = lines[2];
    std::string bottom = lines[3];
    const auto erase_label = [](std::string &text, const char *label) {
        const std::size_t at = text.find(label);
        if (at != std::string::npos) {
            text.replace(at, 3, "   ");
        }
    };
    erase_label(top, "5' ");
    erase_label(bottom, "3' ");
    const auto trim_end = [](std::string &text, const char *label) {
        const std::size_t at = text.rfind(label);
        if (at != std::string::npos && at + 3 == text.size()) {
            text.erase(at);
        }
    };
    trim_end(top, " 3'");
    trim_end(bottom, " 5'");
    // the labels took three columns on each line
    const auto cut = [](std::string &text) {
        text.erase(0, std::min<std::size_t>(3, text.size()));
    };
    cut(top);
    cut(bars);
    cut(bottom);
    return top + "\n" + bars + "\n" + bottom;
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

std::optional<DrawnHairpin> hairpin_drawn(std::string_view strand,
                                          const ThermoConditions &conditions) {
    const std::string one = checked_strand(strand);
    if (one.size() > max_structure_length) {
        throw std::invalid_argument("a folded strand may have at most " +
                                    std::to_string(max_structure_length) +
                                    " bases");
    }
    std::string drawing;
    const auto found = run(one, one, conditions, thal_hairpin, &drawing);
    if (!found) {
        return std::nullopt;
    }
    std::string pairs = dot_bracket(drawing, one);
    if (pairs.empty()) {
        pairs = std::string(one.size(), '.');
    }
    return DrawnHairpin{*found, std::move(pairs)};
}

std::optional<DrawnDimer> duplex_drawn(std::string_view first,
                                       std::string_view second,
                                       const ThermoConditions &conditions) {
    const std::string one = checked_strand(first);
    const std::string two = checked_strand(second);
    if (std::min(one.size(), two.size()) > max_structure_length) {
        throw std::invalid_argument("one of two strands may have at most " +
                                    std::to_string(max_structure_length) +
                                    " bases");
    }
    std::string drawing;
    const auto found = run(one, two, conditions, thal_any, &drawing);
    if (!found) {
        return std::nullopt;
    }
    return DrawnDimer{*found, dimer_text(drawing)};
}

} // namespace openprimer
