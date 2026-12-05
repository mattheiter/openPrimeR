#include "reference_matcher.hpp"

#include <cctype>
#include <stdexcept>
#include <string_view>

namespace openprimer::testing {

namespace {

// the bases of an IUPAC code, written out
std::string_view bases(char symbol) {
    switch (std::toupper(static_cast<unsigned char>(symbol))) {
    case 'A':
        return "A";
    case 'C':
        return "C";
    case 'G':
        return "G";
    case 'T':
        return "T";
    case 'R':
        return "AG";
    case 'Y':
        return "CT";
    case 'S':
        return "CG";
    case 'W':
        return "AT";
    case 'K':
        return "GT";
    case 'M':
        return "AC";
    case 'B':
        return "CGT";
    case 'D':
        return "AGT";
    case 'H':
        return "ACT";
    case 'V':
        return "ACG";
    case 'N':
        return "ACGT";
    default:
        throw std::invalid_argument("not an IUPAC code");
    }
}

bool share_a_base(char first, char second) {
    return bases(first).find_first_of(bases(second)) != std::string_view::npos;
}

bool meets_region(std::size_t start, std::size_t length, Region allowed,
                  RegionRule rule) {
    std::size_t inside = 0;
    for (std::size_t position = start; position < start + length; ++position) {
        if (position >= allowed.begin && position < allowed.end) {
            ++inside;
        }
    }
    switch (rule) {
    case RegionRule::within:
        return inside == length;
    case RegionRule::overlap:
        return inside > 0;
    case RegionRule::ignore:
        return true;
    }
    return false;
}

// whether the primer counts at this start, and which positions do not match
bool matches_at(const std::string &primer, const ReferenceTemplate &target,
                std::size_t start, const SearchRules &rules,
                std::uint64_t &mismatches) {
    const std::size_t length = primer.size();
    if (!meets_region(start, length, target.allowed, rules.region)) {
        return false;
    }
    std::size_t count = 0;
    std::size_t n_count = 0;
    mismatches = 0;
    for (std::size_t i = 0; i < length; ++i) {
        const char symbol = target.sequence[start + i];
        if (bases(symbol).size() == 4) {
            ++n_count;
        }
        if (share_a_base(primer[i], symbol)) {
            continue;
        }
        const std::size_t from_end = length - 1 - i;
        if (from_end < max_primer_length &&
            ((rules.required_3prime >> from_end) & 1U) != 0) {
            return false;
        }
        mismatches |= std::uint64_t{1} << i;
        ++count;
    }
    return count <= rules.max_mismatches && n_count <= rules.max_template_n;
}

} // namespace

std::vector<Match>
reference_matches(const std::vector<std::string> &primers,
                  const std::vector<ReferenceTemplate> &templates,
                  const SearchRules &rules) {
    std::vector<Match> result;
    for (std::size_t p = 0; p < primers.size(); ++p) {
        const std::string &primer = primers[p];
        // the mismatch mask has one bit per position
        if (primer.size() > max_primer_length) {
            throw std::invalid_argument("primer too long");
        }
        for (std::size_t t = 0; t < templates.size(); ++t) {
            const std::size_t length = templates[t].sequence.size();
            for (std::size_t start = 0; start + primer.size() <= length;
                 ++start) {
                std::uint64_t mismatches = 0;
                if (matches_at(primer, templates[t], start, rules,
                               mismatches)) {
                    result.push_back({static_cast<std::uint32_t>(p),
                                      static_cast<std::uint32_t>(t),
                                      static_cast<std::uint32_t>(start),
                                      mismatches});
                }
            }
        }
    }
    return result;
}

} // namespace openprimer::testing
