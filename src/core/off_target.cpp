#include "core/off_target.hpp"

#include <algorithm>
#include <bit>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>

#include "core/coverage.hpp"
#include "core/duplex_energy.hpp"
#include "core/matching.hpp"

namespace openprimer {

namespace {

// what a site of a primer is on one strand of the templates
class Placement {
public:
    Placement(std::span<const Primer> primers, std::span<const Strand> intended,
              const TemplateSet &templates, Strand strand,
              const OffTargetRules &rules)
        : primers_(primers), intended_(intended), templates_(&templates),
          strand_(strand), rule_(rules.on_target),
          coding_(strand == Strand::plus ? rules.coding_plus
                                         : rules.coding_minus) {}

    [[nodiscard]] bool on_target(const Match &match) const {
        const Template &target = (*templates_)[match.template_index];
        const Region range =
            start_range(target.length(), target.allowed(),
                        primers_[match.primer].length(), rule_);
        return intended_[match.primer] == strand_ &&
               match.start >= range.begin && match.start < range.end;
    }

    // in positions of the plus strand
    [[nodiscard]] StrandSite site(const Match &match,
                                  bool one_direction) const {
        const Template &target = (*templates_)[match.template_index];
        const std::size_t length = primers_[match.primer].length();
        const bool hit = on_target(match);
        const std::size_t begin = strand_ == Strand::plus
                                      ? match.start
                                      : target.length() - match.start - length;
        const bool wrong_length =
            one_direction && intended_[match.primer] == strand_ && !hit;
        const bool keeps =
            !hit || match.mismatches == 0 || coding_.empty() ||
            keeps_amino_acids(target, primers_[match.primer], match,
                              coding_[match.template_index],
                              strand_ == Strand::minus);
        return {match.primer,
                match.template_index,
                strand_,
                static_cast<std::uint32_t>(begin),
                static_cast<std::uint32_t>(begin + length),
                match.mismatches,
                hit,
                false,
                wrong_length,
                false,
                std::nullopt,
                keeps};
    }

private:
    std::span<const Primer> primers_;
    std::span<const Strand> intended_;
    const TemplateSet *templates_;
    Strand strand_;
    RegionRule rule_;
    const std::vector<Coding> &coding_;
};

SearchRules site_rules(const OffTargetRules &rules, std::size_t mismatches) {
    SearchRules result;
    result.max_mismatches = mismatches;
    result.required_3prime = rules.required_3prime;
    result.max_template_n = rules.max_template_n;
    result.region = RegionRule::ignore;
    return result;
}

// positions that make up the 3' stretch, as required_3prime counts them
std::uint64_t stretch_bits(std::size_t length) noexcept {
    return length >= max_primer_length ? ~std::uint64_t{0}
                                       : (std::uint64_t{1} << length) - 1;
}

// how many sites are copied between looks at the control
constexpr std::size_t poll_every = 1U << 16;

bool has_stretch(const OffTargetRules &rules) noexcept {
    return rules.energy && rules.energy->stretch_3prime > 0;
}

// The sites with more than `beyond` mismatches whose 3' stretch matches: the
// search for few mismatches does not find them.
std::vector<Match> stretch_sites(std::span<const Primer> primers,
                                 const TemplateSet &templates,
                                 const OffTargetRules &rules,
                                 std::size_t beyond, std::size_t max_sites,
                                 ThreadPool &pool, const Control &control,
                                 const SiteFilter &found = {}) {
    SearchRules search = site_rules(rules, max_primer_length);
    search.required_3prime |=
        stretch_bits(rules.energy ? rules.energy->stretch_3prime : 0);
    const SiteFilter more = [&](unsigned worker, const Match &match) {
        return static_cast<std::size_t>(std::popcount(match.mismatches)) >
                   beyond &&
               (!found || found(worker, match));
    };
    return find_sites(primers, templates, search, pool, Sites::all, max_sites,
                      more, control, SearchMethod::automatic, false);
}

// The sites that may still be added: never negative, however many there are.
std::size_t sites_left(const OffTargetRules &rules,
                       const OffTargetReport &report) noexcept {
    return rules.max_sites > report.sites.size()
               ? rules.max_sites - report.sites.size()
               : 0;
}

// All sites of one strand, counted as they are found. Returns false if they do
// not fit; they are all counted even then.
bool add_all_sites(std::span<const Primer> primers, const Placement &placement,
                   const TemplateSet &templates, const OffTargetRules &rules,
                   ThreadPool &pool, const Control &control, bool one_direction,
                   OffTargetReport &report) {
    // one array for each worker, so that they count without sharing
    std::vector<std::vector<std::uint64_t>> counts(
        pool.size(), std::vector<std::uint64_t>(report.counts.size(), 0));
    const SiteFilter count = [&](unsigned worker, const Match &match) {
        const auto mismatches =
            static_cast<std::size_t>(std::popcount(match.mismatches));
        ++counts[worker]
                [(((match.primer * report.count_width) + mismatches) * 2) +
                 (placement.on_target(match) ? 1U : 0U)];
        return true;
    };
    bool fits = true;
    std::vector<Match> matches;
    const std::size_t room = sites_left(rules, report);
    // both searches count all they find, even if it does not fit
    const auto keep = [&](const auto &search) {
        try {
            const std::vector<Match> found = search();
            matches.insert(matches.end(), found.begin(), found.end());
        } catch (const ResultTooLarge &) {
            if (!rules.summarize) {
                throw;
            }
            fits = false;
        }
    };
    keep([&] {
        return find_sites(
            primers, templates, site_rules(rules, rules.max_mismatches), pool,
            Sites::all, room, count, control, SearchMethod::automatic, false);
    });
    if (has_stretch(rules)) {
        keep([&] {
            return stretch_sites(primers, templates, rules,
                                 rules.max_mismatches, room, pool, control,
                                 count);
        });
    }
    if (matches.size() > room) {
        if (!rules.summarize) {
            throw ResultTooLarge("there are " + std::to_string(matches.size()) +
                                 " binding sites on one strand, but only " +
                                 std::to_string(room) + " were allowed");
        }
        fits = false;
    }
    for (const auto &part : counts) {
        for (std::size_t i = 0; i < part.size(); ++i) {
            report.counts[i] += part[i];
        }
    }
    if (!fits) {
        // a summary replaces the sites: do not keep what does not fit
        return false;
    }
    report.sites.reserve(report.sites.size() + matches.size());
    for (std::size_t i = 0; i < matches.size(); ++i) {
        if (control.poll && (i % poll_every) == 0) {
            control.poll();
        }
        report.sites.push_back(placement.site(matches[i], one_direction));
    }
    return true;
}

// the sites of one strand that a summary keeps
void add_summary(std::span<const Primer> primers, const Placement &placement,
                 const TemplateSet &templates, const OffTargetRules &rules,
                 ThreadPool &pool, const Control &control, bool one_direction,
                 OffTargetReport &report) {
    const std::size_t room = sites_left(rules, report);
    const std::string too_large =
        "even a summary of the binding sites holds more than the " +
        std::to_string(rules.max_sites) + " that were allowed";
    std::vector<Match> kept;
    try {
        kept = find_sites(
            primers, templates,
            site_rules(rules, std::min(rules.max_mismatches,
                                       rules.max_product_mismatches)),
            pool, Sites::all, room, {}, control);
        if (has_stretch(rules)) {
            const std::vector<Match> more = stretch_sites(
                primers, templates, rules,
                std::min(rules.max_mismatches, rules.max_product_mismatches),
                room, pool, control);
            kept.insert(kept.end(), more.begin(), more.end());
        }
        for (const PlacedSite &best : find_best_by_region(
                 primers, templates, site_rules(rules, rules.max_mismatches),
                 rules.on_target, pool, rules.max_sites, {}, control)) {
            kept.push_back(best.match);
        }
    } catch (const ResultTooLarge &) {
        throw ResultTooLarge(too_large);
    }
    const auto place = [](const Match &match) {
        return std::tuple(match.primer, match.template_index, match.start);
    };
    std::sort(kept.begin(), kept.end(), [&](const Match &a, const Match &b) {
        return place(a) < place(b);
    });
    kept.erase(std::unique(kept.begin(), kept.end()), kept.end());
    if (kept.size() > room) {
        throw ResultTooLarge(too_large);
    }
    for (const Match &match : kept) {
        report.sites.push_back(placement.site(match, one_direction));
    }
}

// Orders the sites by template, begin, strand and primer: no two sites are
// alike in all of these. Sorting by template is a count; the templates are then
// sorted side by side.
void order_sites(std::size_t templates, ThreadPool &pool,
                 const Control &control, std::vector<StrandSite> &sites) {
    std::vector<std::size_t> first(templates + 1, 0);
    for (const StrandSite &site : sites) {
        ++first[site.template_index + 1];
    }
    std::partial_sum(first.begin(), first.end(), first.begin());
    std::vector<StrandSite> ordered(sites.size());
    std::vector<std::size_t> next(first.begin(), first.end() - 1);
    for (const StrandSite &site : sites) {
        ordered[next[site.template_index]++] = site;
    }
    pool.parallel_for(
        templates, 16,
        [&](const Chunk &part) {
            for (std::size_t t = part.begin; t < part.end; ++t) {
                const auto at = [&](std::size_t index) {
                    return ordered.begin() +
                           static_cast<std::ptrdiff_t>(first[index]);
                };
                std::sort(at(t), at(t + 1),
                          [](const StrandSite &a, const StrandSite &b) {
                              return std::tie(a.begin, a.strand, a.primer) <
                                     std::tie(b.begin, b.strand, b.primer);
                          });
            }
        },
        control);
    sites = std::move(ordered);
}

// a strict order, so that the products that are kept do not depend on anything
bool better(const Product &a, const Product &b) {
    const double none = std::numeric_limits<double>::infinity();
    const double first = a.free_energy.value_or(none);
    const double second = b.free_energy.value_or(none);
    return std::tie(first, a.mismatches, a.length, a.plus_site, a.minus_site) <
           std::tie(second, b.mismatches, b.length, b.plus_site, b.minus_site);
}

// Says which sites bind, and with energy rules computes the free energy of the
// candidates, once for equal pairs of primer and site.
void judge_sites(std::span<const Primer> primers, const TemplateSet &plus,
                 const TemplateSet &minus, const OffTargetRules &rules,
                 ThreadPool &pool, const Control &control,
                 std::vector<StrandSite> &sites) {
    const auto few = [&](const StrandSite &site) {
        return static_cast<std::size_t>(std::popcount(site.mismatches)) <=
               rules.max_product_mismatches;
    };
    if (!rules.energy) {
        for (StrandSite &site : sites) {
            site.binds = few(site);
        }
        return;
    }
    const EnergyRules &energy = *rules.energy;
    const auto candidate = [&](const StrandSite &site) {
        const std::size_t length = primers[site.primer].length();
        const auto matches = [&](std::uint64_t from_end) {
            return (site.mismatches & required_positions(from_end, length)) ==
                   0;
        };
        return matches(1) &&
               (few(site) || (has_stretch(rules) &&
                              matches(stretch_bits(energy.stretch_3prime))));
    };
    // a pair is the primer and the bases of the template as it reads them; the
    // key starts with the primer
    std::unordered_map<std::string, std::size_t> known;
    std::vector<const std::string *> keys;
    std::vector<std::uint32_t> primer_of;
    std::vector<std::size_t> pair_of(sites.size(), 0);
    std::string key;
    for (std::size_t i = 0; i < sites.size(); ++i) {
        const StrandSite &site = sites[i];
        if (!candidate(site)) {
            continue;
        }
        const Template &target =
            (site.strand == Strand::plus ? plus : minus)[site.template_index];
        const std::size_t length = site.end - site.begin;
        const std::size_t start = site.strand == Strand::plus
                                      ? site.begin
                                      : target.length() - site.end;
        key.assign(std::to_string(site.primer));
        key.push_back(':');
        for (std::size_t j = 0; j < length; ++j) {
            key.push_back(static_cast<char>(target.at(start + j)));
        }
        const auto [at, added] = known.try_emplace(key, keys.size());
        if (added) {
            keys.push_back(&at->first);
            primer_of.push_back(site.primer);
        }
        pair_of[i] = at->second;
    }
    ThermoConditions conditions = energy.conditions;
    conditions.temperature = ThermoConditions{}.temperature;
    std::vector<std::optional<double>> energies(keys.size());
    pool.parallel_for(
        keys.size(), 16,
        [&](const Chunk &part) {
            std::vector<BaseMask> primer;
            std::vector<BaseMask> site;
            for (std::size_t p = part.begin; p < part.end; ++p) {
                const Primer &source = primers[primer_of[p]];
                const std::size_t length = source.length();
                primer.resize(length);
                site.resize(length);
                const std::string &pair = *keys[p];
                for (std::size_t j = 0; j < length; ++j) {
                    primer[j] = source.at(j);
                    site[j] =
                        static_cast<BaseMask>(pair[pair.size() - length + j]);
                }
                energies[p] = binding_energy(primer, site, conditions);
            }
        },
        control);
    for (std::size_t i = 0; i < sites.size(); ++i) {
        StrandSite &site = sites[i];
        if (candidate(site)) {
            site.free_energy = energies[pair_of[i]];
            site.binds = !site.free_energy ||
                         *site.free_energy <= energy.max_free_energy;
        }
        site.wrong_length = site.wrong_length && site.binds;
    }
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
        if (sites[i].strand != Strand::plus || !sites[i].binds) {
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
            if (minus.strand != Strand::minus || !minus.binds ||
                minus.begin < sites[i].end || minus.end > limit ||
                (sites[i].on_target && minus.on_target)) {
                continue;
            }
            sites[i].in_product = true;
            minus.in_product = true;
            ++report.product_count;
            Product product{
                static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(j),
                minus.end - sites[i].begin,
                static_cast<std::uint32_t>(std::popcount(sites[i].mismatches) +
                                           std::popcount(minus.mismatches)),
                std::nullopt};
            const std::optional<double> plus_energy = sites[i].free_energy;
            if (plus_energy && minus.free_energy) {
                product.free_energy =
                    std::max(*plus_energy, *minus.free_energy);
            }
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
    for (const auto &coding : {rules.coding_plus, rules.coding_minus}) {
        if (!coding.empty() && coding.size() != plus.size()) {
            throw std::invalid_argument(
                "off-target check: the reading frames do not belong to the "
                "templates");
        }
    }
    if (rules.max_sites > std::numeric_limits<std::uint32_t>::max()) {
        throw std::invalid_argument("off-target check: too many sites allowed");
    }
    const bool one_direction =
        std::adjacent_find(intended.begin(), intended.end(),
                           std::not_equal_to<>()) == intended.end();
    OffTargetReport report;
    // more mismatches than a primer has positions cannot occur
    report.count_width =
        std::min(has_stretch(rules) ? max_primer_length : rules.max_mismatches,
                 max_primer_length) +
        1;
    report.counts.assign(primers.size() * report.count_width * 2, 0);
    const Placement forward(primers, intended, plus, Strand::plus, rules);
    const Placement backward(primers, intended, minus, Strand::minus, rules);
    // both strands are searched even if the first does not fit, to count them
    const bool first = add_all_sites(primers, forward, plus, rules, pool,
                                     control, one_direction, report);
    const bool second = add_all_sites(primers, backward, minus, rules, pool,
                                      control, one_direction, report);
    if (!first || !second) {
        report.summarized = true;
        report.sites = {};
        add_summary(primers, forward, plus, rules, pool, control, one_direction,
                    report);
        add_summary(primers, backward, minus, rules, pool, control,
                    one_direction, report);
    }
    order_sites(plus.size(), pool, control, report.sites);
    judge_sites(primers, plus, minus, rules, pool, control, report.sites);
    find_products(rules, control, report);
    return report;
}

} // namespace openprimer
