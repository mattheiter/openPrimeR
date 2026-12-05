#include "core/off_target.hpp"

#include <algorithm>
#include <bit>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>

#include "core/coverage.hpp"

namespace openprimer {

namespace {

// the sites of one strand, in positions of the plus strand
void add_sites(std::span<const Primer> primers,
               std::span<const Strand> intended, const TemplateSet &templates,
               Strand strand, bool one_direction, const OffTargetRules &rules,
               ThreadPool &pool, const Control &control,
               std::vector<StrandSite> &sites) {
    SearchRules search_rules;
    search_rules.max_mismatches = rules.max_mismatches;
    search_rules.required_3prime = rules.required_3prime;
    search_rules.max_template_n = rules.max_template_n;
    search_rules.region = RegionRule::ignore;
    const std::vector<Match> matches =
        find_sites(primers, templates, search_rules, pool, Sites::all,
                   rules.max_sites - sites.size(), {}, control);
    sites.reserve(sites.size() + matches.size());
    for (const Match &match : matches) {
        const Template &target = templates[match.template_index];
        const std::size_t length = primers[match.primer].length();
        const Region range = start_range(target.length(), target.allowed(),
                                         length, rules.on_target);
        const bool on_target = intended[match.primer] == strand &&
                               match.start >= range.begin &&
                               match.start < range.end;
        const std::size_t begin = strand == Strand::plus
                                      ? match.start
                                      : target.length() - match.start - length;
        const bool wrong_length =
            one_direction && intended[match.primer] == strand && !on_target;
        sites.push_back({match.primer, match.template_index, strand,
                         static_cast<std::uint32_t>(begin),
                         static_cast<std::uint32_t>(begin + length),
                         match.mismatches, on_target, false, wrong_length});
    }
}

// a strict order, so that the products that are kept do not depend on anything
bool better(const Product &a, const Product &b) {
    return std::tie(a.mismatches, a.length, a.plus_site, a.minus_site) <
           std::tie(b.mismatches, b.length, b.plus_site, b.minus_site);
}

// Counts the products of sites ordered by template and begin, marks their sites
// and keeps the best ones.
void find_products(const OffTargetRules &rules, const Control &control,
                   OffTargetReport &report) {
    std::vector<StrandSite> &sites = report.sites;
    // a heap with the worst of the kept products on top
    std::vector<Product> &kept = report.products;
    std::size_t looked = 0;
    for (std::size_t i = 0; i < sites.size(); ++i) {
        if (sites[i].strand != Strand::plus) {
            continue;
        }
        const std::size_t limit = sites[i].begin + rules.max_product_length;
        // the facing site starts after this one ends, so it follows it
        for (std::size_t j = i + 1;
             j < sites.size() &&
             sites[j].template_index == sites[i].template_index &&
             sites[j].begin < limit;
             ++j) {
            // many sites close together make many pairs: stay interruptible
            if (++looked % 65536 == 0) {
                if (control.poll) {
                    control.poll();
                }
                if (control.cancel != nullptr && control.cancel->cancelled()) {
                    throw Cancelled();
                }
                if (control.deadline && Clock::now() >= *control.deadline) {
                    throw TimedOut();
                }
            }
            StrandSite &minus = sites[j];
            if (minus.strand != Strand::minus || minus.begin < sites[i].end ||
                minus.end > limit || (sites[i].on_target && minus.on_target)) {
                continue;
            }
            sites[i].in_product = true;
            minus.in_product = true;
            ++report.product_count;
            const Product product{
                static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(j),
                minus.end - sites[i].begin,
                static_cast<std::uint32_t>(std::popcount(sites[i].mismatches) +
                                           std::popcount(minus.mismatches))};
            if (kept.size() < rules.max_products) {
                kept.push_back(product);
                std::push_heap(kept.begin(), kept.end(), better);
            } else if (!kept.empty() && better(product, kept.front())) {
                std::pop_heap(kept.begin(), kept.end(), better);
                kept.back() = product;
                std::push_heap(kept.begin(), kept.end(), better);
            }
        }
    }
    std::sort_heap(kept.begin(), kept.end(), better);
}

} // namespace

OffTargetReport check_off_targets(std::span<const Primer> primers,
                                  std::span<const Strand> intended,
                                  const TemplateSet &plus,
                                  const TemplateSet &minus,
                                  const OffTargetRules &rules, ThreadPool &pool,
                                  const Control &control) {
    if (intended.size() != primers.size() || plus.size() != minus.size()) {
        throw std::invalid_argument(
            "off-target check: primers or strands do not belong together");
    }
    for (std::size_t t = 0; t < plus.size(); ++t) {
        if (plus[t].length() != minus[t].length()) {
            throw std::invalid_argument("off-target check: the strands of '" +
                                        plus[t].name() + "' differ in length");
        }
    }
    if (rules.max_sites > std::numeric_limits<std::uint32_t>::max()) {
        throw std::invalid_argument("off-target check: too many sites allowed");
    }
    const bool one_direction =
        std::adjacent_find(intended.begin(), intended.end(),
                           std::not_equal_to<>()) == intended.end();
    OffTargetReport report;
    add_sites(primers, intended, plus, Strand::plus, one_direction, rules, pool,
              control, report.sites);
    add_sites(primers, intended, minus, Strand::minus, one_direction, rules,
              pool, control, report.sites);
    std::sort(
        report.sites.begin(), report.sites.end(),
        [](const StrandSite &a, const StrandSite &b) {
            return std::tie(a.template_index, a.begin, a.strand, a.primer) <
                   std::tie(b.template_index, b.begin, b.strand, b.primer);
        });
    find_products(rules, control, report);
    return report;
}

} // namespace openprimer
