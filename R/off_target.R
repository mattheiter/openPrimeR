# Where the primers of given sets bind, on both strands of the provided
# templates: the events of evaluation and the off-target check.

#' Templates Prepared for Evaluating Primer Sets
#'
#' Encodes the templates on both strands once, for any number of calls of
#' \code{\link{core_off_targets}}. The result cannot be saved and loaded again.
#'
#' @param template.df Template data frame.
#'
#' @return An object of class \code{openPrimeR_strands}.
#' @keywords internal
core_prepare_templates <- function(template.df) {
    plus <- stats::setNames(as.character(template.df$Sequence),
        template.df$ID)
    width <- nchar(plus)
    pointer <- rcpp_prepare_strands(plus,
        as.integer(template.df$Allowed_Start_fw) - 1L,
        as.integer(template.df$Allowed_End_fw),
        width - as.integer(template.df$Allowed_End_rev),
        width - as.integer(template.df$Allowed_Start_rev) + 1L,
        core_threads())
    structure(list(pointer = pointer, count = length(plus)),
        class = "openPrimeR_strands")
}

#' Largest Number of Binding Sites of an Off-Target Search
#'
#' A primer binds a good share of the templates at the mismatches allowed, so
#' the sites of a search grow with the number of primers times the number of
#' templates; a fixed limit stops a design of many templates after it has done
#' the work. The limit is a million sites or, for large searches, twice that
#' product, but never more than 25 million (about 1.5 GB of sites).
#'
#' @param primers The number of sequences searched.
#' @param templates The number of templates.
#'
#' @return The limit, a number.
#' @keywords internal
off_target_site_limit <- function(primers, templates) {
    min(max(1e6, 2 * primers * templates), 2.5e7)
}

#' Binding of a Primer Set on Both Strands of the Templates
#'
#' Searches every sequence of a primer set on both strands of the templates.
#' A site is on target if it lies on the strand the sequence is meant for and in
#' the allowed region of its template for that direction. Two sites that bind
#' and face each other, one on each strand, within a maximum distance are a
#' likely product; products of two sites on target are the intended ones and are
#' not listed.
#'
#' Whether a site binds is judged by its free energy at 37 C. Candidates are the
#' sites with up to \code{product.mismatches} mismatches and those, with any
#' number of mismatches, whose last \code{stretch.3prime} positions all match,
#' in both cases with a matching 3' terminal base. A candidate binds if its free
#' energy is at most \code{max.free.energy}, or if none can be computed. A
#' lower free energy on target does not excuse a site; the difference between
#' the two is reported. With \code{max.free.energy = NA} no energies are
#' computed and every site with up to \code{product.mismatches} mismatches
#' binds.
#'
#' If the set has sequences for one direction only, the primer of the other
#' direction is not known. A site off target on the strand the sequences are
#' meant for can then give a product of the wrong length with it.
#'
#' If there are more sites than \code{max.sites} and \code{summarize} is set,
#' the result keeps all sites with up to \code{product.mismatches} mismatches,
#' all candidates, and beyond that the best site of each sequence on each strand
#' of a template, inside and outside the allowed region. The counts of sites are
#' exact.
#'
#' Only the provided templates are examined. Binding anywhere else, for example
#' in genomic DNA or a host transcriptome, is not checked.
#'
#' @param primer.df Primer data frame.
#' @param template.df Template data frame, or the same prepared with
#' \code{\link{core_prepare_templates}} for several primer sets.
#' @param allowed.mismatches Number of mismatches up to which a primer binds.
#' @param allowed.region.definition Whether a site on target has to lie in the
#' allowed region entirely (\code{within}) or in part (\code{any}).
#' @param max.product.length The longest product that is reported.
#' @param product.mismatches Only sites with so few mismatches make products.
#' @param max.sites The largest number of sites to report. \code{NULL} (the
#' default) lets it grow with the search, see
#' \code{\link{off_target_site_limit}}.
#' @param max.products So many products are listed, those whose weaker site
#' binds most strongly, then with the fewest mismatches and the shortest; all
#' are counted.
#' @param summarize Whether to summarize rather than fail if there are more
#' sites than \code{max.sites}.
#' @param max.free.energy The highest free energy in kcal/mol at 37 C with which
#' a site binds, or \code{NA} to judge sites by their mismatches alone.
#' @param stretch.3prime Sites with so many matching positions at the 3' end are
#' candidates whatever their other mismatches; 0 for none.
#' @param pcr The PCR conditions of a \code{DesignSettings} object, as returned
#' by \code{PCR}, or \code{NULL} for 50 mM potassium, 1.5 mM magnesium and
#' 200 nM primer.
#' @param coding \code{NULL}, or a list with the codings of the templates for
#' the directions \code{fw} and \code{rev} as of \code{\link{template_coding}}:
#' the column \code{keeps_amino_acids} of the sites then says whether a site on
#' target with mismatches keeps the amino acids of an expressed region.
#'
#' @return A list with a data frame \code{sites} (rows of \code{primer.df} and
#' of the templates, the \code{direction} of the sequence, \code{strand},
#' \code{start} and \code{end} on the forward strand, \code{mismatches},
#' \code{mismatch_3prime} (the mismatch closest to the 3' end, 1 for the last
#' position, \code{NA} without mismatches), \code{on_target},
#' \code{in_product} and \code{wrong_length}, the last for sites of that kind
#' in a set with one direction, \code{binds}, \code{free_energy} (of the
#' candidates, else \code{NA}) and \code{free_energy_difference} (to the
#' strongest site on target of the same sequence on the same template, \code{NA}
#' without one; positive if the site binds more weakly)),
#' \code{mismatch_position} (the mismatched primer positions of all sites in the
#' order of the sites), a data frame \code{products} (rows of \code{sites},
#' \code{template}, \code{length}, \code{mismatches} and \code{free_energy},
#' that of the weaker site), the \code{product_count}, a data frame
#' \code{counts} of all sites by sequence, number of mismatches and whether on
#' target, the flag \code{summarized}, the \code{rules} of the search and the
#' \code{scope} of the check in words.
#' @keywords internal
core_off_targets <- function(primer.df, template.df, allowed.mismatches = 3,
    allowed.region.definition = c("within", "any"), max.product.length = 3000,
    product.mismatches = 3, max.sites = NULL, max.products = 1e4,
    summarize = TRUE, max.free.energy = -9, stretch.3prime = 10,
    pcr = NULL, coding = NULL) {
    allowed.region.definition <- match.arg(allowed.region.definition)
    if (!inherits(template.df, "openPrimeR_strands")) {
        template.df <- core_prepare_templates(template.df)
    }
    entries <- do.call(rbind, lapply(c("fw", "rev"), function(direction) {
        column <- if (direction == "fw") "Forward" else "Reverse"
        sequences <- as.character(primer.df[[column]])
        used <- which(!is.na(sequences) & sequences != "")
        data.frame(primer = used, sequence = sequences[used],
            direction = rep.int(direction, length(used)),
            stringsAsFactors = FALSE)
    }))
    primers <- stats::setNames(entries$sequence,
        primer.df$ID[entries$primer])
    if (is.null(max.sites)) {
        max.sites <- off_target_site_limit(length(primers), template.df$count)
    }
    # where a site on target has mismatches, whether it keeps the amino acids
    # of an expressed region (as for coverage)
    code <- function(direction) {
        if (is.null(coding)) {
            none <- integer()
            return(list(state = none, begin = none, phase = none))
        }
        coding[[direction]]
    }
    plus <- code("fw")
    minus <- code("rev")
    found <- rcpp_off_targets(primers, entries$direction == "rev",
        template.df$pointer, allowed.region.definition,
        as.integer(allowed.mismatches), as.integer(max.product.length),
        as.integer(product.mismatches), max.sites, max.products, summarize,
        as.numeric(max.free.energy), as.integer(stretch.3prime),
        if (is.null(pcr)) numeric(0) else pcr_concentrations(pcr),
        as.integer(plus$state), as.integer(plus$begin),
        as.integer(plus$phase), as.integer(minus$state),
        as.integer(minus$begin), as.integer(minus$phase), core_threads())
    # sequences back to the rows of the primer data frame
    rows <- function(table) {
        table$direction <- entries$direction[table$primer]
        table$primer <- entries$primer[table$primer]
        first <- c("primer", "direction")
        table[, c(first, setdiff(names(table), first))]
    }
    products <- found$products
    sites <- rows(found$sites)
    sites$free_energy_difference <- on_target_difference(sites)
    products$template <- sites$template[products$plus_site]
    list(sites = sites, mismatch_position = found$mismatch_position,
        products = products, product_count = found$product_count,
        counts = rows(found$counts), summarized = found$summarized,
        rules = list(allowed.mismatches = allowed.mismatches,
            product.mismatches = product.mismatches,
            max.free.energy = max.free.energy,
            stretch.3prime = stretch.3prime,
            primers = nrow(primer.df), templates = template.df$count,
            pairs = intersect(entries$primer[entries$direction == "fw"],
                entries$primer[entries$direction == "rev"])),
        scope = paste("Only the provided templates were checked.",
            "Off-target binding to other sequences is not examined."))
}

#' Free Energies Compared with Binding on Target
#'
#' @param sites Sites of \code{\link{core_off_targets}}.
#'
#' @return For every site, its free energy less the lowest one of a site on
#' target of the same sequence on the same template; \code{NA} if either is
#' missing.
#' @keywords internal
on_target_difference <- function(sites) {
    # one number for a sequence on a template, much faster than pasting
    key <- (sites$primer * 2 + (sites$direction == "rev")) *
        (max(sites$template, 0) + 1) + sites$template
    on <- sites$on_target & !is.na(sites$free_energy)
    # in this order the first one of a key is its strongest
    chosen <- which(on)[order(sites$free_energy[on])]
    best <- sites$free_energy[chosen]
    sites$free_energy - best[match(key, key[chosen])]
}

#' Coverage that Follows from Binding Sites
#'
#' Applies criteria to the sites of \code{\link{core_off_targets}} without
#' searching again: a primer covers a template if one of its sites on target
#' meets them. A primer with sequences for both directions covers the templates
#' that both of them cover.
#'
#' @param report Result of \code{\link{core_off_targets}}.
#' @param allowed.mismatches Number of mismatches up to which a site counts, at
#' most that of the search.
#' @param min.mismatch.3prime A site counts only if none of its mismatches is
#' closer to the 3' end than this, 1 being the last position.
#'
#' @return A logical matrix with a row for each primer and a column for each
#' template.
#' @keywords internal
core_event_coverage <- function(report,
    allowed.mismatches = report$rules$allowed.mismatches,
    min.mismatch.3prime = 1) {
    rules <- report$rules
    if (allowed.mismatches > rules$allowed.mismatches) {
        stop("The search allowed ", rules$allowed.mismatches,
            " mismatches only. Search again to allow more.")
    }
    # a summary keeps the sites with the fewest mismatches, not the others
    incomplete <- report$summarized &&
        allowed.mismatches > rules$product.mismatches
    if (incomplete && min.mismatch.3prime > 1) {
        stop("The sites were summarized, so a rule on the 3' end cannot be ",
            "applied beyond ", rules$product.mismatches, " mismatches. ",
            "Search again with fewer mismatches or more sites.")
    }
    sites <- report$sites
    clear <- is.na(sites$mismatch_3prime) |
        sites$mismatch_3prime >= min.mismatch.3prime
    keep <- sites$on_target & sites$mismatches <= allowed.mismatches & clear
    covered <- function(direction) {
        chosen <- keep & sites$direction == direction
        result <- matrix(FALSE, rules$primers, rules$templates)
        result[cbind(sites$primer[chosen], sites$template[chosen])] <- TRUE
        result
    }
    fw <- covered("fw")
    rev <- covered("rev")
    result <- fw | rev
    pairs <- rules$pairs
    result[pairs, ] <- fw[pairs, , drop = FALSE] & rev[pairs, , drop = FALSE]
    result
}
