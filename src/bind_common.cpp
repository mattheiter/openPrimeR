#include "bind_common.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <utility>

namespace openprimer::r {

std::string label(const Rcpp::CharacterVector &strings, R_xlen_t index,
                  const char *what) {
    const SEXP names = strings.attr("names");
    if (!Rf_isNull(names)) {
        const auto name = Rcpp::as<std::string>(STRING_ELT(names, index));
        if (!name.empty()) {
            return name;
        }
    }
    return std::string(what) + " " + std::to_string(index + 1);
}

std::vector<std::string> strings(const Rcpp::CharacterVector &values,
                                 const char *what) {
    std::vector<std::string> result;
    result.reserve(static_cast<std::size_t>(values.size()));
    for (R_xlen_t i = 0; i < values.size(); ++i) {
        if (Rcpp::CharacterVector::is_na(values[i])) {
            Rcpp::stop("%s is NA", label(values, i, what));
        }
        result.emplace_back(CHAR(STRING_ELT(values, i)));
    }
    return result;
}

std::uint64_t count_argument(double value, const char *what) {
    if (std::isnan(value) || value < 0) {
        Rcpp::stop("%s must be a number that is not negative.", what);
    }
    // 2^64 is the first double that no std::uint64_t holds
    constexpr double beyond = 18446744073709551616.0;
    if (value >= beyond) {
        return std::numeric_limits<std::uint64_t>::max();
    }
    return static_cast<std::uint64_t>(value);
}

Control control(double timeout_seconds) {
    if (std::isnan(timeout_seconds) || timeout_seconds < 0) {
        Rcpp::stop("The timeout must be a number of seconds, not negative.");
    }
    Control result;
    // runs on R's thread and throws if the user interrupted
    result.poll = [] { Rcpp::checkUserInterrupt(); };
    // a deadline further away than this is none
    constexpr double longest = 1e8;
    if (std::isfinite(timeout_seconds) && timeout_seconds < longest) {
        result.deadline =
            Clock::now() + std::chrono::duration_cast<Clock::duration>(
                               std::chrono::duration<double>(timeout_seconds));
    }
    return result;
}

PcrConditions pcr_conditions(const Rcpp::NumericVector &concentrations) {
    if (concentrations.size() != 7) {
        Rcpp::stop("seven concentrations are needed");
    }
    return {.sodium = concentrations[0],
            .magnesium = concentrations[1],
            .potassium = concentrations[2],
            .tris = concentrations[3],
            .dntp = concentrations[4],
            .primer = concentrations[5],
            .template_dna = concentrations[6]};
}

std::vector<Primer> primers(const Rcpp::CharacterVector &sequences) {
    const std::vector<std::string> text = strings(sequences, "primer");
    std::vector<Primer> result;
    result.reserve(text.size());
    for (std::size_t p = 0; p < text.size(); ++p) {
        result.emplace_back(
            text[p], label(sequences, static_cast<R_xlen_t>(p), "primer"));
    }
    return result;
}

std::vector<Template> templates(const Rcpp::CharacterVector &sequences,
                                const Rcpp::IntegerVector &region_begin,
                                const Rcpp::IntegerVector &region_end,
                                ThreadPool &pool, bool reverse) {
    // everything that asks R first: its interface is for this thread only
    const std::vector<std::string> text = strings(sequences, "template");
    if (static_cast<std::size_t>(region_begin.size()) != text.size() ||
        static_cast<std::size_t>(region_end.size()) != text.size()) {
        Rcpp::stop("each template needs one allowed region");
    }
    std::vector<std::string> names;
    std::vector<Region> regions;
    names.reserve(text.size());
    regions.reserve(text.size());
    for (std::size_t t = 0; t < text.size(); ++t) {
        const auto index = static_cast<R_xlen_t>(t);
        const auto length = static_cast<int>(text[t].size());
        int begin = region_begin[index];
        int end = region_end[index];
        if (begin == NA_INTEGER || end == NA_INTEGER) {
            begin = 0;
            end = 0;
        }
        begin = std::clamp(begin, 0, length);
        end = std::clamp(end, begin, length);
        names.push_back(label(sequences, index, "template"));
        regions.push_back(Region{static_cast<std::size_t>(begin),
                                 static_cast<std::size_t>(end)});
    }
    std::vector<std::optional<Template>> encoded(text.size());
    pool.parallel_for(
        text.size(), 16,
        [&](const Chunk &part) {
            for (std::size_t t = part.begin; t < part.end; ++t) {
                if (reverse) {
                    encoded[t].emplace(reverse_complement(text[t], names[t]),
                                       names[t], regions[t]);
                } else {
                    encoded[t].emplace(text[t], names[t], regions[t]);
                }
            }
        },
        control(R_PosInf));
    std::vector<Template> result;
    result.reserve(text.size());
    for (std::optional<Template> &target : encoded) {
        result.push_back(std::move(*target));
    }
    return result;
}

std::vector<Coding> codings(const Rcpp::IntegerVector &state,
                            const Rcpp::IntegerVector &begin,
                            const Rcpp::IntegerVector &phase,
                            R_xlen_t templates) {
    if (state.size() == 0) {
        return {};
    }
    if (state.size() != templates || begin.size() != templates ||
        phase.size() != templates) {
        Rcpp::stop("the coding has to be given for every template");
    }
    std::vector<Coding> result(static_cast<std::size_t>(templates));
    for (R_xlen_t t = 0; t < templates; ++t) {
        if (state[t] < 0 || state[t] > 2 || begin[t] < 0 || phase[t] < 0 ||
            phase[t] > 2) {
            Rcpp::stop("invalid coding of template %d",
                       static_cast<int>(t) + 1);
        }
        result[static_cast<std::size_t>(t)] = {
            static_cast<CodingState>(state[t]),
            static_cast<std::size_t>(begin[t]),
            static_cast<std::uint8_t>(phase[t])};
    }
    return result;
}

SiteFilter coding_filter(const std::vector<Primer> &primers,
                         const TemplateSet &templates,
                         const std::vector<Coding> &coding,
                         RegionRule definition, bool reverse) {
    if (coding.empty()) {
        return {};
    }
    return [&primers, &templates, &coding, definition,
            reverse](unsigned, const Match &match) {
        if (match.mismatches == 0) {
            return true;
        }
        const Template &target = templates[match.template_index];
        const Primer &primer = primers[match.primer];
        const Region starts = start_range(target.length(), target.allowed(),
                                          primer.length(), definition);
        return match.start < starts.begin || match.start >= starts.end ||
               keeps_amino_acids(target, primer, match,
                                 coding[match.template_index], reverse);
    };
}

} // namespace openprimer::r