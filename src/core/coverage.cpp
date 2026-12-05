#include "core/coverage.hpp"

#include <algorithm>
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

std::vector<Match> find_sites(std::span<const Primer> primers,
                              const TemplateSet &templates,
                              const SearchRules &rules, ThreadPool &pool,
                              Sites which, std::size_t max_sites,
                              const SiteFilter &filter, const Control &control,
                              SearchMethod method) {
    std::vector<std::vector<Match>> found(pool.size());
    // counted past the limit, so that the error does not depend on the threads
    std::atomic<std::size_t> total{0};
    const auto keep = [&](unsigned worker, const Match &match) {
        if (total.fetch_add(1, std::memory_order_relaxed) < max_sites) {
            found[worker].push_back(match);
        }
    };
    search(
        primers, templates, rules, pool,
        [&](unsigned worker, std::span<const Match> matches) {
            if (which == Sites::best) {
                if (const Match *best = best_site(worker, matches, filter)) {
                    keep(worker, *best);
                }
                return;
            }
            for (const Match &match : matches) {
                if (!filter || filter(worker, match)) {
                    keep(worker, match);
                }
            }
        },
        control, method);
    if (total.load() > max_sites) {
        throw ResultTooLarge("there are " + std::to_string(total.load()) +
                             " binding sites, more than the " +
                             std::to_string(max_sites) + " that were allowed");
    }
    std::vector<Match> result;
    result.reserve(total.load());
    for (auto &part : found) {
        result.insert(result.end(), part.begin(), part.end());
        part = {};
    }
    std::sort(result.begin(), result.end(), [](const Match &a, const Match &b) {
        return std::tie(a.primer, a.template_index, a.start) <
               std::tie(b.primer, b.template_index, b.start);
    });
    return result;
}

} // namespace openprimer
