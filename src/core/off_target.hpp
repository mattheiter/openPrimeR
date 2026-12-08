#ifndef OPENPRIMER_CORE_OFF_TARGET_HPP
#define OPENPRIMER_CORE_OFF_TARGET_HPP

// Where the primers of a set bind on both strands of the provided templates,
// as intended and otherwise; nothing outside them is looked at.
//
// A site binds if it has at most max_product_mismatches mismatches. With
// energy rules it is judged by its free energy instead: candidates are the
// sites with so few mismatches and those, with any number of them, whose last
// stretch_3prime positions all match, in both cases with a matching 3'
// terminal base; a candidate binds if its free energy is at most the cutoff,
// or if there is none to be had. Lower on-target energies do not excuse a site.
//
// A site is on target if it lies on the strand its primer is meant for and in
// the allowed region of its template for that strand. Two sites that bind make
// a likely product if they face each other, one on each strand without
// overlapping, so that extending both gives at most max_product_length
// positions. Products of two sites that are both on target are the intended
// ones and are left out.
//
// In a set whose primers are all meant for one strand, the primer of the other
// direction is not known. A site on that one strand but off target can then
// give a product of an unintended length with it, and is marked.
//
// A search for many mismatches can find more sites than fit into memory. The
// report then either fails or, if asked to, summarizes: it keeps every site
// with up to max_product_mismatches and every candidate of the energy rules, so
// that the products stay complete, and
// beyond that the best site of each primer on each strand of a template inside
// and outside the allowed region. The counts of sites are exact either way.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

#include "core/coding.hpp"
#include "core/execution.hpp"
#include "core/search.hpp"
#include "core/thermo.hpp"

namespace openprimer {

enum class Strand : std::uint8_t { plus, minus };

struct EnergyRules {
    // the temperature is not used: energies are those at 37 C
    ThermoConditions conditions;
    double max_free_energy = -9; // kcal/mol
    // sites with so many matching positions at the 3' end are candidates too;
    // 0 for none
    std::size_t stretch_3prime = 10;
};

struct OffTargetRules {
    // sites: SearchRules without a region
    std::size_t max_mismatches = 3;
    std::uint64_t required_3prime = 0;
    std::size_t max_template_n = 2;
    // how a site has to lie in an allowed region to be on target
    RegionRule on_target = RegionRule::within;
    std::size_t max_product_length = 3000;
    // only sites with so few mismatches, and the candidates of a 3' stretch,
    // make products
    std::size_t max_product_mismatches = 3;
    // nothing: sites bind by their mismatches alone
    std::optional<EnergyRules> energy;
    // How the templates are translated where the primers of one strand bind,
    // one entry per template (see Coding); empty for no check. A site on target
    // with mismatches then says whether it keeps the amino acids.
    std::vector<Coding> coding_plus;
    std::vector<Coding> coding_minus;
    // more sites than this do not fit into the report
    std::size_t max_sites = 1000000;
    // whether to summarize then, rather than fail with ResultTooLarge
    bool summarize = false;
    // so many products are listed, the best ones; all are counted
    std::size_t max_products = 10000;
};

struct StrandSite {
    std::uint32_t primer = 0;
    std::uint32_t template_index = 0;
    Strand strand = Strand::plus;
    // the positions [begin, end) of the plus strand that the primer covers
    std::uint32_t begin = 0;
    std::uint32_t end = 0;
    // as in Match: positions of the primer, counted from its 5' end
    std::uint64_t mismatches = 0;
    bool on_target = false;
    bool in_product = false; // of any product that is not intended
    // off target on the only strand that the set has primers for
    bool wrong_length = false; // with energy rules, only if it binds
    bool binds = false;
    // with energy rules, of the candidates: kcal/mol at 37 C, if there is one
    std::optional<double> free_energy;
    // false for a site on target with mismatches that change an amino acid of
    // an expressed region; the primer still binds there
    bool keeps_amino_acids = true;
    bool operator==(const StrandSite &) const = default;
};

struct Product {
    // indices into OffTargetReport::sites
    std::uint32_t plus_site = 0;
    std::uint32_t minus_site = 0;
    std::uint32_t length = 0;
    std::uint32_t mismatches = 0; // of both sites together
    // that of the weaker of the two sites, if both have one
    std::optional<double> free_energy;
    bool operator==(const Product &) const = default;
};

struct OffTargetReport {
    // ordered by template, begin, strand and primer
    std::vector<StrandSite> sites;
    // the strongest weaker site first (energy rules), then the fewest
    // mismatches, the shortest and by sites
    std::vector<Product> products;
    std::uint64_t product_count = 0;
    // whether sites were left out
    bool summarized = false;
    // all sites that were found, by primer, number of mismatches (below
    // count_width) and whether on target; see count()
    std::vector<std::uint64_t> counts;
    std::size_t count_width = 0;
    [[nodiscard]] std::uint64_t
    count(std::size_t primer, std::size_t mismatches, bool on_target) const {
        return counts.at((((primer * count_width) + mismatches) * 2) +
                         (on_target ? 1U : 0U));
    }
};

// `intended` says for each primer which strand it is meant to bind. The two
// sets hold the same templates: `plus` as given, `minus` their reverse
// complements, each with the allowed region of its own strand.
OffTargetReport check_off_targets(std::span<const Primer> primers,
                                  std::span<const Strand> intended,
                                  const TemplateSet &plus,
                                  const TemplateSet &minus,
                                  const OffTargetRules &rules, ThreadPool &pool,
                                  const Control &control = {});

} // namespace openprimer

#endif
