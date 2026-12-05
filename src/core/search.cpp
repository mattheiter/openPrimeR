#include "core/search.hpp"

#include <algorithm>
#include <limits>
#include <tuple>
#include <utility>

#include "core/scan.hpp"
#include "core/seed_index.hpp"

namespace openprimer {

TemplateSet::TemplateSet(std::vector<Template> templates)
    : templates_(std::move(templates)) {
    constexpr std::size_t limit = std::numeric_limits<std::uint32_t>::max();
    if (templates_.size() > limit) {
        throw InvalidSequence("too many templates");
    }
    std::size_t words = 0;
    offsets_.reserve(templates_.size());
    for (const Template &target : templates_) {
        if (target.length() > limit) {
            throw InvalidSequence("sequence '" + target.name() +
                                  "' is too long to be searched");
        }
        offsets_.push_back(words);
        words += (target.length() / word_bits) + 2;
    }
    for (auto &plane : planes_) {
        plane.assign(words, 0);
    }
    for (std::size_t t = 0; t < templates_.size(); ++t) {
        const Template &target = templates_[t];
        for (std::size_t at = 0; at <= target.length(); at += word_bits) {
            const std::size_t word = offsets_[t] + (at / word_bits);
            std::array<std::uint64_t, base_count> bases{};
            for (std::size_t base = 0; base < base_count; ++base) {
                bases[base] = target.window(base, at);
            }
            for (unsigned code = 1; code <= any_base; ++code) {
                std::uint64_t shared = 0;
                for (std::size_t base = 0; base < base_count; ++base) {
                    if (((code >> base) & 1U) != 0) {
                        shared |= bases[base];
                    }
                }
                planes_[code - 1U][word] = shared;
            }
        }
    }
}

namespace {

// Above this share of positions to verify, or with fewer primers than this, the
// scan is expected to be faster. Set from measurements (ticket E3-03).
constexpr double max_load = 0.05;
constexpr std::size_t min_indexed = 128;

} // namespace

void search(std::span<const Primer> primers, const TemplateSet &templates,
            const SearchRules &rules, ThreadPool &pool, const MatchSink &sink,
            const Control &control, SearchMethod method) {
    if (primers.size() > std::numeric_limits<std::uint32_t>::max()) {
        throw InvalidSequence("too many primers");
    }
    std::vector<SeedPlan> plans(primers.size());
    std::vector<std::uint32_t> indexed;
    std::vector<std::uint32_t> scanned;
    std::size_t max_length = 0;
    for (std::size_t p = 0; p < primers.size(); ++p) {
        if (method != SearchMethod::scan) {
            plans[p] = plan_seeds(primers[p], rules);
        }
        const bool take = plans[p].usable() && (method == SearchMethod::index ||
                                                plans[p].load <= max_load);
        if (take) {
            indexed.push_back(static_cast<std::uint32_t>(p));
            max_length = std::max(max_length, primers[p].length());
        } else {
            plans[p] = {};
            scanned.push_back(static_cast<std::uint32_t>(p));
        }
    }
    if (method == SearchMethod::automatic && indexed.size() < min_indexed) {
        scanned.insert(scanned.end(), indexed.begin(), indexed.end());
        std::sort(scanned.begin(), scanned.end());
        indexed.clear();
    }
    if (!indexed.empty() && templates.size() > 0) {
        const SeedIndex index(templates, plans, max_length, rules, pool,
                              control);
        const std::size_t chunk = std::clamp<std::size_t>(
            indexed.size() / (std::size_t{64} * pool.size()), 1, 256);
        std::vector<std::vector<Match>> scratch(pool.size());
        pool.parallel_for(
            indexed.size(), chunk,
            [&](const Chunk &part) {
                std::vector<Match> &matches = scratch[part.worker];
                for (std::size_t n = part.begin; n < part.end; ++n) {
                    if (part.stop.requested()) {
                        return;
                    }
                    const std::uint32_t p = indexed[n];
                    index.find(primers[p], plans[p], p, matches);
                    // one batch for each template
                    const std::span<const Match> all(matches);
                    for (std::size_t from = 0, to = 0; from < all.size();
                         from = to) {
                        while (to < all.size() &&
                               all[to].template_index ==
                                   all[from].template_index) {
                            ++to;
                        }
                        sink(part.worker, all.subspan(from, to - from));
                    }
                }
            },
            control);
    }
    scan_selected(primers, scanned, templates, rules, pool, sink, control);
}

std::vector<Match> search_matches(std::span<const Primer> primers,
                                  const TemplateSet &templates,
                                  const SearchRules &rules, ThreadPool &pool,
                                  const Control &control, SearchMethod method) {
    std::vector<std::vector<Match>> found(pool.size());
    search(
        primers, templates, rules, pool,
        [&](unsigned worker, std::span<const Match> matches) {
            found[worker].insert(found[worker].end(), matches.begin(),
                                 matches.end());
        },
        control, method);
    std::vector<Match> result;
    for (const auto &part : found) {
        result.insert(result.end(), part.begin(), part.end());
    }
    std::sort(result.begin(), result.end(), [](const Match &a, const Match &b) {
        return std::tie(a.primer, a.template_index, a.start) <
               std::tie(b.primer, b.template_index, b.start);
    });
    return result;
}

} // namespace openprimer
