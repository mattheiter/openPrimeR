#include "core/search.hpp"

#include <algorithm>
#include <limits>
#include <utility>

#include "core/scan.hpp"
#include "core/seed_index.hpp"

namespace openprimer {

TemplateSet::TemplateSet(std::vector<Template> templates, ThreadPool *pool,
                         const Control &control)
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
    // each template has words of its own, so they can be filled side by side
    const auto fill = [&](std::size_t t) {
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
    };
    if (pool == nullptr) {
        for (std::size_t t = 0; t < templates_.size(); ++t) {
            fill(t);
        }
        return;
    }
    pool->parallel_for(
        templates_.size(), 16,
        [&](const Chunk &part) {
            for (std::size_t t = part.begin; t < part.end; ++t) {
                fill(t);
            }
        },
        control);
}

namespace {

// Above this share of positions to verify, or with fewer primers than this, the
// scan is expected to be faster. Building the index costs as much as scanning
// some primers, more of them the faster the scan is. Set from measurements
// (tickets E3-03 and E3-06).
constexpr double max_load = 0.05;

std::size_t min_indexed() noexcept {
    switch (best_scan_kernel()) {
    case ScanKernel::quads:
        return 512;
    case ScanKernel::pairs:
        return 256;
    default:
        return 128;
    }
}

// Hands the matches on a template to the templates that repeat it, moved along
// with their allowed regions.
void copy_to_repeats(const TemplateSet &templates, const Repeats &repeats,
                     std::span<const Match> batch, std::vector<Match> &copy,
                     unsigned worker, const MatchSink &sink) {
    if (!repeats.any()) {
        return;
    }
    const std::uint32_t source = batch.front().template_index;
    const std::size_t from = templates[source].allowed().begin;
    for (const std::uint32_t target : repeats.copies[source]) {
        const std::size_t to = templates[target].allowed().begin;
        copy.assign(batch.begin(), batch.end());
        for (Match &match : copy) {
            match.template_index = target;
            match.start = static_cast<std::uint32_t>(match.start - from + to);
        }
        sink(worker, copy);
    }
}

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
    if (method != SearchMethod::scan) {
        pool.parallel_for(
            primers.size(), 1024,
            [&](const Chunk &part) {
                for (std::size_t p = part.begin; p < part.end; ++p) {
                    plans[p] = plan_seeds(primers[p], rules);
                }
            },
            control);
    }
    for (std::size_t p = 0; p < primers.size(); ++p) {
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
    if (method == SearchMethod::automatic && indexed.size() < min_indexed()) {
        scanned.insert(scanned.end(), indexed.begin(), indexed.end());
        std::sort(scanned.begin(), scanned.end());
        indexed.clear();
    }
    if (!indexed.empty() && templates.size() > 0) {
        const Repeats repeats = find_repeats(templates, rules);
        pair_blocks(primers, indexed, templates, repeats, max_length, rules,
                    plans, pool, control);
        const SeedIndex index(templates, plans, max_length, rules, pool,
                              control, &repeats);
        const std::size_t chunk = std::clamp<std::size_t>(
            indexed.size() / (std::size_t{64} * pool.size()), 1, 256);
        std::vector<std::vector<Match>> scratch(pool.size());
        std::vector<std::vector<Match>> copied(pool.size());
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
                        const auto batch = all.subspan(from, to - from);
                        sink(part.worker, batch);
                        copy_to_repeats(templates, repeats, batch,
                                        copied[part.worker], part.worker, sink);
                    }
                }
            },
            control);
    }
    scan_selected(primers, scanned, templates, rules, pool, sink, control);
}

} // namespace openprimer
