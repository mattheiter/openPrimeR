#ifndef OPENPRIMER_BIND_COMMON_HPP
#define OPENPRIMER_BIND_COMMON_HPP

// Shared by the bindings: character vectors to core types and back, and the
// supervision of core computations by R.

#include <Rcpp.h>

#include <cstdint>
#include <string>
#include <vector>

#include "core/coding.hpp"
#include "core/conditions.hpp"
#include "core/coverage.hpp"
#include "core/execution.hpp"
#include "core/matching.hpp"
#include "core/search.hpp"
#include "core/sequence.hpp"

namespace openprimer::r {

// how an element is called in messages: its name, or what it is and its number
std::string label(const Rcpp::CharacterVector &strings, R_xlen_t index,
                  const char *what);

// the elements as C++ strings; NA is an error
std::vector<std::string> strings(const Rcpp::CharacterVector &values,
                                 const char *what);

// A count or limit given as a double: NaN and negative values are errors, and a
// value beyond what the type holds (Inf, for no limit) is the largest value.
std::uint64_t count_argument(double value, const char *what);

// R interrupts stop the computation; a finite timeout gives it a deadline
Control control(double timeout_seconds);

// PCR conditions from seven concentrations in mol/l: sodium, magnesium,
// potassium, Tris, dNTPs, primer and template
PcrConditions pcr_conditions(const Rcpp::NumericVector &concentrations);

// the primers, checked and named for messages
std::vector<Primer> primers(const Rcpp::CharacterVector &sequences);

// Templates with allowed regions [begin, end), counted from 0, or their reverse
// complements, with the regions counted on those. A region may reach past its
// template; NA leaves it empty. Encoded by the threads of the pool.
std::vector<Template> templates(const Rcpp::CharacterVector &sequences,
                                const Rcpp::IntegerVector &region_begin,
                                const Rcpp::IntegerVector &region_end,
                                ThreadPool &pool, bool reverse = false);

// the coding of every template, or none if the vectors are empty
std::vector<Coding> codings(const Rcpp::IntegerVector &state,
                            const Rcpp::IntegerVector &begin,
                            const Rcpp::IntegerVector &phase,
                            R_xlen_t templates);

// A mismatched site in the allowed region only counts if it keeps the amino
// acids; the product of a site outside the region is not the protein's
// concern. Empty if there is no coding. It refers to its arguments.
SiteFilter coding_filter(const std::vector<Primer> &primers,
                         const TemplateSet &templates,
                         const std::vector<Coding> &coding,
                         RegionRule definition, bool reverse);

} // namespace openprimer::r

#endif
