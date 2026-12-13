#ifndef OPENPRIMER_CORE_COVERAGE_HPP
#define OPENPRIMER_CORE_COVERAGE_HPP

// What a search is for: which templates each primer covers (design), and the
// sites themselves (evaluation). Both reduce the matches as they are found and
// never hold more of them than asked for.
//
// A search finds sites by the matching rules. Further criteria, such as binding
// energies or the effect on amino acids, are a SiteFilter. Of the sites of a
// primer on a template that pass it, the best one has the fewest mismatches,
// and of those the first start.

#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/execution.hpp"
#include "core/search.hpp"

namespace openprimer {

// whether a site passes; called from the threads of the pool
using SiteFilter = std::function<bool(unsigned worker, const Match &match)>;

// the result of a search would not fit into the memory it was given
struct ResultTooLarge : std::length_error {
    using std::length_error::length_error;
};

// the best of the matches of one primer on one template that pass the filter,
// or nullptr
const Match *best_site(unsigned worker, std::span<const Match> matches,
                       const SiteFilter &filter);

// One bit row per primer, one bit per template, in one block of memory.
class CoverageMatrix {
public:
    // throws ResultTooLarge if the rows would need more than max_bytes
    CoverageMatrix(std::size_t primers, std::size_t templates,
                   std::size_t max_bytes);

    [[nodiscard]] std::size_t primers() const noexcept { return primers_; }
    [[nodiscard]] std::size_t templates() const noexcept { return templates_; }
    [[nodiscard]] std::size_t words_per_row() const noexcept { return words_; }
    // bit t % 64 of word t / 64 says that the primer covers template t
    [[nodiscard]] std::span<const std::uint64_t> row(std::size_t primer) const {
        return std::span(bits_).subspan(primer * words_, words_);
    }
    [[nodiscard]] bool covers(std::size_t primer, std::size_t index) const {
        return ((row(primer)[index / word_bits] >> (index % word_bits)) & 1U) !=
               0;
    }
    // how many templates the primer covers
    [[nodiscard]] std::size_t count(std::size_t primer) const;

    // not to be called by two threads for the same primer and the same 64
    // templates at once
    void set(std::size_t primer, std::size_t index) noexcept {
        bits_[(primer * words_) + (index / word_bits)] |=
            std::uint64_t{1} << (index % word_bits);
    }
    // the same rules as for set()
    void reset(std::size_t primer, std::size_t index) noexcept {
        bits_[(primer * words_) + (index / word_bits)] &=
            ~(std::uint64_t{1} << (index % word_bits));
    }

private:
    std::size_t primers_;
    std::size_t templates_;
    std::size_t words_;
    std::vector<std::uint64_t> bits_;
};

// A choice of templates, to ask many primers whether they cover all of them. It
// looks only at the words of a row that hold one of the templates: usually a
// few of many.
class RequiredTemplates {
public:
    // `bits` as a row of a CoverageMatrix
    explicit RequiredTemplates(std::span<const std::uint64_t> bits) {
        for (std::size_t w = 0; w < bits.size(); ++w) {
            if (bits[w] != 0) {
                words_.push_back({w, bits[w]});
            }
        }
    }
    [[nodiscard]] bool empty() const noexcept { return words_.empty(); }
    [[nodiscard]] bool
    covered_by(std::span<const std::uint64_t> row) const noexcept {
        for (const Word &word : words_) {
            if ((word.bits & ~row[word.index]) != 0) {
                return false;
            }
        }
        return true;
    }

private:
    struct Word {
        std::size_t index;
        std::uint64_t bits;
    };
    std::vector<Word> words_;
};

// which templates each primer covers
CoverageMatrix
find_coverage(std::span<const Primer> primers, const TemplateSet &templates,
              const SearchRules &rules, ThreadPool &pool, std::size_t max_bytes,
              const SiteFilter &filter = {}, const Control &control = {},
              SearchMethod method = SearchMethod::automatic);

enum class Sites : std::uint8_t {
    all,
    best // one per primer and template
};

// The sites that pass the filter, ordered by primer, template and start, or in
// no particular order if the caller sorts them anyway. Throws ResultTooLarge,
// saying how many there are, if they are more than max_sites.
std::vector<Match>
find_sites(std::span<const Primer> primers, const TemplateSet &templates,
           const SearchRules &rules, ThreadPool &pool, Sites which,
           std::size_t max_sites, const SiteFilter &filter = {},
           const Control &control = {},
           SearchMethod method = SearchMethod::automatic, bool ordered = true);

struct PlacedSite {
    Match match;
    bool in_region = false;
    bool operator==(const PlacedSite &) const = default;
};

// For every primer and template, the best site that meets the region rule
// `definition` for the template's allowed region and the best one that does
// not, as far as there are any. Every site of the templates is searched,
// whatever rules.region says. Ordered by primer and template, the site in the
// region first. Throws ResultTooLarge as find_sites does.
std::vector<PlacedSite> find_best_by_region(
    std::span<const Primer> primers, const TemplateSet &templates,
    SearchRules rules, RegionRule definition, ThreadPool &pool,
    std::size_t max_sites, const SiteFilter &filter = {},
    const Control &control = {}, SearchMethod method = SearchMethod::automatic);

} // namespace openprimer

#endif
