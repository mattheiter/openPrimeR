#include "bind_common.hpp"

#include <chrono>
#include <cmath>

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

Control control(double timeout_seconds) {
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

} // namespace openprimer::r
