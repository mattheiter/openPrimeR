#ifndef OPENPRIMER_TESTS_REFERENCE_MATCHER_HPP
#define OPENPRIMER_TESTS_REFERENCE_MATCHER_HPP

// The matching rules of core/matching.hpp, character by character. Every faster
// search is compared with this one, so it shares no code with them and stays as
// simple as possible.

#include <string>
#include <vector>

#include "core/matching.hpp"

namespace openprimer::testing {

struct ReferenceTemplate {
    std::string sequence;
    Region allowed;
};

// all sites, ordered by primer, template and start
std::vector<Match>
reference_matches(const std::vector<std::string> &primers,
                  const std::vector<ReferenceTemplate> &templates,
                  const SearchRules &rules);

} // namespace openprimer::testing

#endif
