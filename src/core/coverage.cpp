#include "core/coverage.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <limits>
#include <tuple>

namespace openprimer {

const Match *best_site(unsigned worker, std::span<const Match> matches,
                       const SiteFilter &filter) {
    const Match *best = nullptr;
    int fewest = std::numeric_limits<int>::max();
    for (const Match &match : matches) {
        const int count = std::popcount(match.mismatches);
        // the filter may be expensive: ask only about sites that could win
        if (count < fewest && (!filter || filter(worker, match))) {
            best = &match;
            fewest = count;
        }
    }
    return best;
}

CoverageMatrix::CoverageMatrix(std::size_t primers, std::size_t templates,
                               std::size_t max_bytes)
    : primers_(primers), templates_(templates),
      words_((templates + word_bits - 1) / word_bits) {
    const std::size_t limit = max_bytes / sizeof(std::uint64_t);
    if (words_ != 0 && primers_ > limit / words_) {
        throw ResultTooLarge("the coverage of " + std::to_string(primers_) +
                             " primers on " + std::to_string(templates_) +
                             " templates needs more than " +
                             std::to_string(max_bytes) + " bytes");
    }
    bits_.assign(primers_ * words_, 0);
}

std::size_t CoverageMatrix::count(std::size_t primer) const {
    std::size_t result = 0;
    for (const std::uint64_t word : row(primer)) {
        result += static_cast<std::size_t>(std::popcount(word));
    }
    return result;
}

CoverageMatrix find_coverage(std::span<const Primer> primers,
                             const TemplateSet &templates,
                             const SearchRules &rules, ThreadPool &pool,
                             std::size_t max_bytes, const SiteFilter &filter,
                             const Control &control, SearchMethod method) {
    CoverageMatrix result(primers.size(), templates.size(), max_bytes);
    search(
        primers, templates, rules, pool,
        [&](unsigned worker, std::span<const Match> matches) {
            const Match &first = matches.front();
            if (!filter || best_site(worker, matches, filter) != nullptr) {
                result.set(first.primer, first.template_index);
            }
        },
        control, method);
    return result;
}

namespace {

// What the workers of a search keep, up to a limit for all of them together
template <class Row> class Collected {
public:
    Collected(unsigned workers, std::size_t limit)
        : parts_(workers), limit_(limit) {}

    void add(unsigned worker, const Row &row) {
        // counted past the limit, so that the error does not depend on threads
        if (total_.fetch_add(1, std::memory_order_relaxed) < limit_) {
            parts_[worker].push_back(row);
        }
    }

    // all rows, as the workers found them; throws ResultTooLarge if there were
    // more than the limit
    std::vector<Row> all() {
        const std::size_t total = total_.load();
        if (total > limit_) {
            throw ResultTooLarge("there are " + std::to_string(total) +
                                 " binding sites, more than the " +
                                 std::to_string(limit_) + " that were allowed");
        }
        std::vector<Row> result;
        result.reserve(total);
        for (auto &part : parts_) {
            result.insert(result.end(), part.begin(), part.end());
            part = {};
        }
        return result;
    }

    // all rows in the order of `key`
    template <class Key> std::vector<Row> sorted(Key key) {
        std::vector<Row> result = all();
        std::sort(result.begin(), result.end(),
                  [&](const Row &a, const Row &b) { return key(a) < key(b); });
        return result;
    }

private:
    std::vector<std::vector<Row>> parts_;
    std::size_t limit_;
    std::atomic<std::size_t> total_{0};
};

} // namespace

std::vector<Match> find_sites(std::span<const Primer> primers,
                              const TemplateSet &templates,
                              const SearchRules &rules, ThreadPool &pool,
                              Sites which, std::size_t max_sites,
                              const SiteFilter &filter, const Control &control,
                              SearchMethod method, bool ordered) {
    Collected<Match> found(pool.size(), max_sites);
    search(
        primers, templates, rules, pool,
        [&](unsigned worker, std::span<const Match> matches) {
            if (which == Sites::best) {
                if (const Match *best = best_site(worker, matches, filter)) {
                    found.add(worker, *best);
                }
                return;
            }
            for (const Match &match : matches) {
                if (!filter || filter(worker, match)) {
                    found.add(worker, match);
                }
            }
        },
        control, method);
    if (!ordered) {
        return found.all();
    }
    return found.sorted([](const Match &match) {
        return std::tuple(match.primer, match.template_index, match.start);
    });
}

std::vector<PlacedSite>
find_best_by_region(std::span<const Primer> primers,
                    const TemplateSet &templates, SearchRules rules,
                    RegionRule definition, ThreadPool &pool,
                    std::size_t max_sites, const SiteFilter &filter,
                    const Control &control, SearchMethod method) {
    rules.region = RegionRule::ignore;
    Collected<PlacedSite> found(pool.size(), max_sites);
    std::vector<std::array<std::vector<Match>, 2>> scratch(pool.size());
    search(
        primers, templates, rules, pool,
        [&](unsigned worker, std::span<const Match> matches) {
            const Match &first = matches.front();
            const Template &target = templates[first.template_index];
            const Region range =
                start_range(target.length(), target.allowed(),
                            primers[first.primer].length(), definition);
            auto &[inside, outside] = scratch[worker];
            inside.clear();
            outside.clear();
            for (const Match &match : matches) {
                const bool in_region =
                    match.start >= range.begin && match.start < range.end;
                (in_region ? inside : outside).push_back(match);
            }
            if (const Match *best = best_site(worker, inside, filter)) {
                found.add(worker, {*best, true});
            }
            if (const Match *best = best_site(worker, outside, filter)) {
                found.add(worker, {*best, false});
            }
        },
        control, method);
    return found.sorted([](const PlacedSite &site) {
        return std::tuple(site.match.primer, site.match.template_index,
                          !site.in_region);
    });
}

} // namespace openprimer
