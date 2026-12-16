# Result tables of an evaluation (ticket E5-03): typed tables that are linked by
# primer and template IDs, and a view with the columns of version 1.

# The rules that decide whether a binding event counts as coverage. Taken from
# the coverage constraints of the settings when they are active; without them
# there is no rule on the 3' end, and the binding is limited by the gate of the
# design (E9-19): the free energy at the annealing temperature (`temperature`,
# Celsius) must be at most the cutoff `max.free.energy` (kcal/mol) of a primer
# of one variant, lower by `per.variant` for each factor e of its variants.
coverage_rules <- function(settings) {
    cvg <- cvg_constraints(settings)
    # a mismatch at the last base of the primer never counts, as in design
    min_3prime <- 2
    if ("terminal_mismatch_pos" %in% names(cvg)) {
        value <- as.numeric(cvg$terminal_mismatch_pos["min"])
        if (!is.na(value)) {
            min_3prime <- value
        }
    }
    # the gate of the coverage is the same for design and evaluation
    cutoff <- gate_cutoff(settings)
    options <- conOptions(settings)
    list(allowed.mismatches = options$allowed_mismatches,
        region = options$allowed_region_definition,
        min.mismatch.3prime = min_3prime, max.free.energy = cutoff,
        temperature = gate_temperature(settings),
        per.variant = gate_per_variant(settings),
        amino.acid.rule = !isFALSE(as.logical(options$amino_acid_rule)))
}

#' Binding Events
#'
#' One row per primer sequence, template and site: where the sequence binds,
#' how many mismatches it has, how strongly it binds and whether this counts as
#' coverage, and if not why not.
#'
#' @param primer.df Primer data frame.
#' @param template.df Template data frame.
#' @param settings A \code{DesignSettings} object.
#' @param max.sites The largest number of sites to examine.
#'
#' @return A data frame with the columns \code{primer} and \code{template}
#' (IDs), \code{direction}, \code{strand}, \code{start} and \code{end} (on the
#' forward strand), \code{mismatches}, \code{mismatch_3prime} (the mismatch
#' closest to the 3' end, 1 for the last position), \code{free_energy} (kcal/mol
#' at 37 C, \code{NA} if not computed), \code{annealing_margin} (by how many
#' kcal/mol the free energy at the annealing temperature is below the cutoff of
#' the primer, negative for a site that binds too weakly; \code{NA} where it is
#' not computed), \code{on_target}, \code{status}
#' (\code{binds}, \code{rejected} or \code{off target}), \code{reason} and
#' \code{positions} (the mismatched primer positions as \code{(3,17)}). The
#' rules that were applied are in the attribute \code{rules}.
#' @keywords internal
find_binding_events <- function(primer.df, template.df, settings,
    max.sites = 1e6) {
    rules <- coverage_rules(settings)
    coding <- NULL
    if (rules$amino.acid.rule && rules$allowed.mismatches > 0) {
        coding <- list(fw = template_coding(template.df, "fw"),
            rev = template_coding(template.df, "rev"))
    }
    # Sites with up to the allowed mismatches are candidates of the gate, so
    # that each has an energy (product.mismatches). Sites with more mismatches
    # are reported only with a matching 3' stretch (the default). A stretch of
    # one base would report every site with a matching last base, which are
    # millions for a large set.
    found <- core_off_targets(primer.df, template.df,
        rules$allowed.mismatches, rules$region, max.sites = max.sites,
        product.mismatches = rules$allowed.mismatches,
        max.free.energy = 0, pcr = PCR(settings), coding = coding)
    sites <- found$sites
    sites$positions <- mismatch_strings(sites$mismatches,
        found$mismatch_position)
    # Sites with more mismatches than allowed stay only as off-target sites
    # that have a 3' stretch.
    last <- sites$mismatch_3prime
    many <- sites$mismatches > rules$allowed.mismatches
    keep <- !many | is.na(last) | last > 10
    sites <- sites[keep & !(many & sites$on_target), , drop = FALSE]
    ordered <- order(sites$primer, sites$direction, sites$template,
        sites$start)
    sites <- sites[ordered, , drop = FALSE]
    # An anchored region admits only sites that start at its anchor: a site
    # one base further in loses a base of what is to be expressed.
    shifted <- shifted_sites(sites, template.df)
    sites$on_target[shifted] <- FALSE
    # a partner binds outside the templates: any site in them is off target
    partner <- is_partner(primer.df)[sites$primer]
    sites$on_target[partner] <- FALSE
    clear <- is.na(sites$mismatch_3prime) |
        sites$mismatch_3prime >= rules$min.mismatch.3prime
    sites$margin <- annealing_margins(sites, primer.df, template.df, rules,
        settings)
    weak <- !is.na(sites$margin) & sites$margin < 0
    keeps <- is.null(sites$keeps_amino_acids) | sites$keeps_amino_acids
    status <- ifelse(!sites$on_target, "off target",
        ifelse(!clear | weak | !keeps, "rejected", "binds"))
    reason <- rep.int(NA_character_, nrow(sites))
    reason[!sites$on_target] <- "outside the allowed region"
    reason[shifted] <- "not at the start of the anchored region"
    reason[sites$on_target & weak] <- "binding too weak"
    reason[sites$on_target & !clear] <- "mismatch at the 3' end"
    reason[sites$on_target & !keeps] <- "changes an amino acid"
    reason[partner] <- "partner binds within the template"
    events <- data.frame(primer = primer.df$ID[sites$primer],
        template = template.df$ID[sites$template],
        direction = sites$direction, strand = sites$strand,
        start = sites$start, end = sites$end, mismatches = sites$mismatches,
        mismatch_3prime = sites$mismatch_3prime,
        free_energy = sites$free_energy, annealing_margin = sites$margin,
        on_target = sites$on_target,
        status = status, reason = reason, positions = sites$positions,
        stringsAsFactors = FALSE)
    attr(events, "rules") <- rules
    attr(events, "summarized") <- found$summarized
    attr(events, "n_sites") <- nrow(found$sites)
    events
}

# By how many kcal/mol the free energy of each site at the annealing
# temperature is below the cutoff of its primer; negative where the site binds
# too weakly. NA where there is no energy, and for sites with more mismatches
# than allowed, which do not count. The free energy at 37 C stays what is
# reported.
annealing_margins <- function(sites, primer.df, template.df, rules, settings) {
    margin <- rep(NA_real_, nrow(sites))
    use <- which(!is.na(sites$free_energy) &
        sites$mismatches <= rules$allowed.mismatches)
    if (length(use) == 0) {
        return(margin)
    }
    forward <- sites$direction[use] == "fw"
    own <- ifelse(forward, as.character(primer.df$Forward)[sites$primer[use]],
        as.character(primer.df$Reverse)[sites$primer[use]])
    own <- toupper(own)
    read <- toupper(substr(as.character(template.df$Sequence)[sites$template[use]],
        sites$start[use], sites$end[use]))
    minus <- sites$strand[use] == "-"
    read[minus] <- core_reverse_complement(read[minus])
    energy <- rcpp_gate_energies(own, read, pcr_concentrations(PCR(settings)),
        convert_temperature(rules$temperature, "K"), core_threads())
    distinct <- unique(own)
    variants <- vapply(distinct, sequence_degeneracy, numeric(1))
    cutoff <- rules$max.free.energy -
        rules$per.variant * log(variants[match(own, distinct)])
    margin[use] <- cutoff - energy
    margin
}

# The mismatched primer positions of each site as "(3,17)", from the flat vector
# of the positions of all sites in the order of the sites.
mismatch_strings <- function(counts, positions) {
    out <- rep("()", length(counts))
    end <- cumsum(counts)
    # the sites with the same number of mismatches are pasted together, which
    # takes a tenth of the time of pasting site by site
    for (k in setdiff(unique(counts), 0L)) {
        sites <- which(counts == k)
        before <- end[sites] - k
        columns <- lapply(seq_len(k), function(j) positions[before + j])
        out[sites] <- paste0("(", do.call(paste, c(columns, sep = ",")), ")")
    }
    out
}

# Sites in an anchored region that do not start at the anchor (a forward site
# at the first base of the region, a reverse site at its last base).
shifted_sites <- function(sites, template.df) {
    fw <- anchored_templates(template.df, "fw")
    rev <- anchored_templates(template.df, "rev")
    if (!any(fw) && !any(rev)) {
        return(rep(FALSE, nrow(sites)))
    }
    row <- sites$template
    fw_at <- as.integer(template.df$Allowed_Start_fw)[row]
    rev_at <- as.integer(template.df$Allowed_End_rev)[row]
    (sites$direction == "fw" & fw[row] & sites$start != fw_at) |
        (sites$direction == "rev" & rev[row] & sites$end != rev_at)
}

# The shortest amplicon of each template that the sites of the forward and the
# reverse primers give, and whether one is within the allowed lengths. Sites of
# the single-direction rows form the set; a row with both sequences gives its
# own amplicons.
amplicon_lengths <- function(events, primer.df, template.df, fw_rows, rev_rows,
    pairs, amplicon) {
    ids <- template.df$ID
    binds <- events[events$status == "binds", , drop = FALSE]
    inside <- function(width) {
        if (is.null(amplicon)) {
            return(rep(TRUE, length(width)))
        }
        width >= amplicon[1] & width <= amplicon[2]
    }
    sites <- function(direction, rows, column) {
        keep <- binds$direction == direction & binds$primer %in%
            primer.df$ID[rows]
        split(binds[[column]][keep],
            factor(binds$template[keep], ids))
    }
    shortest <- function(start, end) {
        width <- outer(end, start, "-") + 1
        width <- width[inside(width)]
        if (length(width) == 0) NA_integer_ else as.integer(min(width))
    }
    both <- function(start, end) {
        mapply(function(s, e) {
            if (length(s) == 0 || length(e) == 0) {
                return(NA_integer_)
            }
            shortest(s, e)
        }, start, end)
    }
    reach <- function(start, end) {
        lengths(start) > 0 & lengths(end) > 0
    }
    starts <- sites("fw", fw_rows, "start")
    ends <- sites("rev", rev_rows, "end")
    width <- both(starts, ends)
    names(width) <- NULL
    set <- !is.na(width)
    failed <- reach(starts, ends) & !set
    # rows with both sequences: the amplicon of the pair on each template
    pair <- matrix(FALSE, length(pairs), length(ids))
    for (k in seq_along(pairs)) {
        id <- primer.df$ID[pairs[k]]
        own <- binds[binds$primer == id, , drop = FALSE]
        fw_own <- own[own$direction == "fw", , drop = FALSE]
        rev_own <- own[own$direction == "rev", , drop = FALSE]
        own_s <- split(fw_own$start, factor(fw_own$template, ids))
        own_e <- split(rev_own$end, factor(rev_own$template, ids))
        w <- both(own_s, own_e)
        pair[k, ] <- !is.na(w)
        wide <- is.na(width) & !is.na(w)
        width[wide] <- w[wide]
        failed <- failed | (reach(own_s, own_e) & is.na(w) & is.na(width))
    }
    failed <- failed & is.na(width)
    list(set = set, pair = pair, width = width, failed = failed)
}

# Which primer covers which template: a logical matrix, rows primers and columns
# templates, from the events that bind. This is the one meaning of "covered": a
# primer covers the templates that it helps to amplify. In a set of one
# direction these are the templates that it binds (the primer of the other
# direction is not known). A pair covers the templates that both of its
# sequences bind, within an allowed amplicon length. In a set with both
# directions, a forward and a reverse primer in separate rows work together: a
# primer covers a template that it binds if the set has an amplicon of an
# allowed length on it. `mode` is that of the set: a part of it, such as a
# pool (P02), may hold one direction only and still needs both to amplify.
covering_matrix <- function(events, primer.df, template.df, amplicon = NULL,
    mode = get_analysis_mode(primer.df)) {
    partner <- is_partner(primer.df)
    # partners never bind for coverage (also not in events made without flags)
    binds <- events[events$status == "binds" &
            !events$primer %in% primer.df$ID[partner], , drop = FALSE]
    n <- nrow(primer.df)
    cover <- function(direction) {
        rows <- binds[binds$direction == direction, , drop = FALSE]
        result <- matrix(FALSE, n, nrow(template.df),
            dimnames = list(primer.df$ID, template.df$ID))
        at <- cbind(match(rows$primer, primer.df$ID),
            match(rows$template, template.df$ID))
        # sites on templates that are not in the table are left out
        at <- at[!is.na(at[, 1]) & !is.na(at[, 2]), , drop = FALSE]
        result[at] <- TRUE
        result
    }
    fw <- cover("fw")
    rev <- cover("rev")
    result <- fw | rev
    has <- function(column) {
        !is.na(primer.df[[column]]) & primer.df[[column]] != "" & !partner
    }
    pairs <- which(has("Forward") & has("Reverse"))
    result[pairs, ] <- fw[pairs, , drop = FALSE] & rev[pairs, , drop = FALSE]
    if (identical(mode, "both")) {
        fw_rows <- which(has("Forward") & !has("Reverse"))
        rev_rows <- which(has("Reverse") & !has("Forward"))
        amp <- amplicon_lengths(events, primer.df, template.df, fw_rows,
            rev_rows, pairs, amplicon)
        single <- c(fw_rows, rev_rows)
        result[single, ] <- result[single, , drop = FALSE] &
            rep(amp$set, each = length(single))
        result[pairs, ] <- result[pairs, , drop = FALSE] & amp$pair
        attr(result, "width") <- amp$width
        attr(result, "amplicon.failed") <- amp$failed
    }
    attr(result, "pairs") <- pairs
    result
}

# The events with those that bind but cover nothing marked as rejected, for the
# columns that describe the covered templates
covering_events <- function(events, primers, template.df, amplicon = NULL) {
    cover <- covering_matrix(events, primers, template.df, amplicon)
    at <- cbind(match(events$primer, primers$ID),
        match(events$template, template.df$ID))
    counts <- rep(FALSE, nrow(events))
    known <- !is.na(at[, 1]) & !is.na(at[, 2])
    counts[known] <- cover[at[known, , drop = FALSE]]
    events$status[events$status == "binds" & !counts] <- "rejected"
    events
}

# The templates that the set no longer covers without a primer, counted for
# each primer of a covering matrix.
unique_coverage <- function(cover, primer.df,
    mode = get_analysis_mode(primer.df)) {
    if (!identical(mode, "both")) {
        alone <- colSums(cover) == 1
        return(vapply(seq_len(nrow(cover)), function(i) {
            sum(cover[i, ] & alone)
        }, numeric(1)))
    }
    fw <- !is.na(primer.df$Forward) & primer.df$Forward != ""
    rev <- !is.na(primer.df$Reverse) & primer.df$Reverse != ""
    count <- function(rows) colSums(cover[rows, , drop = FALSE])
    forward <- count(fw & !rev)
    reverse <- count(rev & !fw)
    paired <- count(fw & rev)
    # a primer of one direction is needed where no other one of its direction
    # and no pair covers; a pair where neither another pair nor the primers of
    # one direction do
    vapply(seq_len(nrow(cover)), function(i) {
        lost <- if (fw[i] && rev[i]) {
            paired == 1 & forward == 0
        } else if (fw[i]) {
            forward == 1 & paired == 0
        } else {
            reverse == 1 & paired == 0
        }
        sum(cover[i, ] & lost)
    }, numeric(1))
}

# The covering matrix that an evaluation holds, for the given templates
evaluation_cover <- function(ev, primer.df, template.df) {
    row <- match(as.character(template.df$ID), ev$templates$template)
    ids <- as.character(primer.df$ID)
    result <- matrix(FALSE, length(ids), length(row),
        dimnames = list(ids, template.df$ID))
    for (j in which(!is.na(row))) {
        result[ids %in% ev$templates$primers[[row[j]]], j] <- TRUE
    }
    result
}

# Why a template is not covered, the first of these that applies.
uncovered_reasons <- function(events, primer.df, template.df, cover) {
    templates <- template.df$ID
    events <- events[!events$primer %in% primer.df$ID[is_partner(primer.df)], ,
        drop = FALSE]
    reason <- rep.int("no site within the allowed mismatches",
        length(templates))
    # from the weakest to the strongest explanation
    texts <- c("binds outside the allowed region only", "changes an amino acid",
        "binding too weak", "mismatch at the 3' end")
    why <- list(events$status == "off target",
        events$status == "rejected" & events$reason == texts[2],
        events$status == "rejected" & events$reason == texts[3],
        events$status == "rejected" & events$reason == texts[4])
    for (k in seq_along(texts)) {
        reason[templates %in% events$template[why[[k]]]] <- texts[k]
    }
    # one sequence of a pair binds, the other does not
    pairs <- attr(cover, "pairs")
    if (length(pairs) > 0) {
        paired <- events$primer %in% primer.df$ID[pairs]
        binds <- events[events$status == "binds" & paired, , drop = FALSE]
        both <- table(factor(binds$template, levels = templates),
            binds$direction)
        one <- rowSums(both > 0) == 1
        reason[one] <- "only one primer of a pair binds"
    }
    # both directions bind, but the sites are too far apart or too close
    failed <- attr(cover, "amplicon.failed")
    if (!is.null(failed)) {
        reason[failed] <- "no amplicon of the allowed length"
    }
    reason[colSums(cover) > 0] <- NA_character_
    reason
}

#' Result Tables of an Evaluation
#'
#' Evaluates a primer set and returns linked tables that replace the
#' comma-separated columns of a primer data frame: the binding events, the
#' templates with the reason why they are not covered, the primers with their
#' coverage, and a report on the set. The tables are linked by the IDs of
#' primers and templates.
#'
#' @param primer.df Primer data frame.
#' @param template.df Template data frame.
#' @param settings A \code{DesignSettings} object. The allowed mismatches, the
#' region definition, the 3' rule and the free energy cutoff (at 37 C) are taken
#' from it.
#' @param events The binding events of these primers and templates if they are
#' known (see \code{find_binding_events}); they are searched for otherwise.
#'
#' @return A list with the data frames \code{events} (see
#' \code{find_binding_events}), \code{templates} (\code{template}, \code{group},
#' \code{covered}, \code{n_primers}, \code{primers}, a list of the IDs of the
#' primers that cover it, \code{amplicon_length}, the shortest amplicon of the
#' allowed length that the sites of the forward and the reverse primers give,
#' \code{reason}, \code{bound} and \code{binding}, see
#' \code{\link{template_coverage}}), \code{primers} (\code{primer}, \code{direction},
#' \code{covered}, the number of templates that the primer covers (that it
#' helps to amplify: with primers of both directions it needs a primer of the
#' other direction on the
#' template that gives an amplicon of an allowed length), \code{coverage},
#' \code{unique}, the number of templates that the set no longer covers without
#' this primer, \code{off_target}, the number of sites outside the
#' allowed region, and \code{mean_mismatches} of the sites that bind) and
#' \code{set}, a list with the \code{coverage} of the set, \code{by_group}, the
#' coverage of each group of templates, \code{uncovered}, the number of
#' templates for each reason and \code{rules}, the rules applied.
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' tables <- result_tables(primer.df, template.df, settings)
#' tables$set$coverage
#' head(tables$templates)
result_tables <- function(primer.df, template.df, settings = NULL,
    events = NULL) {
    settings <- use_settings(settings)
    template.df <- evaluation_regions(template.df, primer.df)
    if (is.null(events)) {
        events <- find_binding_events(primer.df, template.df, settings)
    }
    amplicon <- design_options(settings)$amplicon
    cover <- covering_matrix(events, primer.df, template.df, amplicon)
    reason <- uncovered_reasons(events, primer.df, template.df, cover)
    n_templates <- nrow(template.df)
    covered <- colSums(cover) > 0
    # the shortest amplicon of the sites that cover a template
    length_of <- attr(cover, "width")
    if (is.null(length_of)) {
        length_of <- rep.int(NA_integer_, n_templates)
    }
    length_of[!covered] <- NA_integer_
    group <- if ("Group" %in% names(template.df)) {
        as.character(template.df$Group)
    } else {
        rep.int(NA_character_, n_templates)
    }
    templates <- data.frame(template = template.df$ID, group = group,
        covered = covered, n_primers = colSums(cover),
        amplicon_length = length_of, reason = reason,
        stringsAsFactors = FALSE)
    templates$bound <- template_bound(
        events[events$status == "binds", , drop = FALSE], cover, primer.df,
        template.df, settings)
    templates$binding <- binding_class(templates$bound)
    templates$primers <- lapply(seq_len(n_templates), function(j) {
        primer.df$ID[cover[, j]]
    })
    shown <- c("template", "group", "covered", "n_primers", "primers",
        "amplicon_length", "reason", "bound", "binding")
    templates <- templates[, shown]
    unique_count <- unique_coverage(cover, primer.df)
    direction <- as.character(primer.df$Direction)
    per_primer <- rowSums(cover)
    binding <- events[events$status == "binds", , drop = FALSE]
    by_primer <- factor(binding$primer, levels = primer.df$ID)
    mismatches <- tapply(binding$mismatches, by_primer, mean)
    off_target <- events$primer[events$status == "off target"]
    off <- table(factor(off_target, levels = primer.df$ID))
    primers <- data.frame(primer = primer.df$ID, direction = direction,
        covered = per_primer, coverage = per_primer / n_templates,
        unique = unique_count, off_target = as.integer(off),
        mean_mismatches = as.numeric(mismatches), stringsAsFactors = FALSE)
    rownames(primers) <- NULL
    by_group <- NULL
    if (!all(is.na(group))) {
        by_group <- data.frame(group = names(tapply(covered, group, mean)),
            templates = as.integer(table(group)[
                names(tapply(covered, group, mean))]),
            coverage = as.numeric(tapply(covered, group, mean)),
            stringsAsFactors = FALSE)
    }
    uncovered <- table(reason[!covered])
    partner <- is_partner(primer.df)
    set <- list(coverage = mean(covered), primers = sum(!partner),
        templates = n_templates, by_group = by_group,
        uncovered = uncovered, rules = attr(events, "rules"))
    # named with the set, so that a tail never applies unnoticed
    if (!is.null(settings) && has_tails(primer_tails(settings))) {
        set$tails <- tail_text(primer_tails(settings))
    }
    if (any(partner)) {
        # listed on their own, not as primers without coverage
        primers <- primers[!partner, ]
        rownames(primers) <- NULL
        set$partners <- partner_table(primer.df, events, settings)
        set$partner_notes <- partner_melting_note(primer.df, settings)
    }
    list(events = events, templates = templates, primers = primers, set = set)
}

#' Version 1 Columns from Result Tables
#'
#' The comma-separated columns of a primer data frame that version 1 reports
#' on binding, derived from the binding events. Only built when requested, one
#' string per primer.
#'
#' @param tables Result of \code{\link{result_tables}}.
#' @param primer.df Primer data frame.
#' @param template.df Template data frame.
#'
#' @return A data frame with a row per primer and the columns
#' \code{primer_coverage}, \code{Coverage_Ratio}, \code{Covered_Seqs},
#' \code{Binding_Position_Start_fw}, \code{Binding_Position_End_fw},
#' \code{Binding_Position_Start_rev}, \code{Binding_Position_End_rev} and
#' \code{Nbr_of_mismatches_fw} and \code{_rev}, in the order of the templates.
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' tables <- result_tables(primer.df, template.df, settings)
#' head(v1_columns(tables, primer.df, template.df)$Covered_Seqs)
v1_columns <- function(tables, primer.df, template.df) {
    events <- tables$events
    binds <- events[events$status == "binds", , drop = FALSE]
    cover <- evaluation_cover(tables, primer.df, template.df)
    n <- nrow(primer.df)
    pasted <- function(direction, column) {
        rows <- binds[binds$direction == direction, , drop = FALSE]
        primer_row <- match(rows$primer, primer.df$ID)
        template_row <- match(rows$template, template.df$ID)
        rows <- rows[order(primer_row, template_row), , drop = FALSE]
        primer_row <- match(rows$primer, primer.df$ID)
        template_row <- match(rows$template, template.df$ID)
        # only the templates that the primer covers
        keep <- cover[cbind(primer_row, template_row)]
        rows <- rows[keep, , drop = FALSE]
        parts <- split(as.character(rows[[column]]),
            factor(rows$primer, levels = primer.df$ID))
        vapply(parts, paste, character(1), collapse = ",", USE.NAMES = FALSE)
    }
    covered_ids <- vapply(seq_len(n), function(i) {
        paste(template.df$Identifier[cover[i, ]], collapse = ",")
    }, character(1))
    data.frame(primer_coverage = rowSums(cover),
        Coverage_Ratio = rowSums(cover) / nrow(template.df),
        Covered_Seqs = covered_ids,
        Binding_Position_Start_fw = pasted("fw", "start"),
        Binding_Position_End_fw = pasted("fw", "end"),
        Binding_Position_Start_rev = pasted("rev", "start"),
        Binding_Position_End_rev = pasted("rev", "end"),
        Nbr_of_mismatches_fw = pasted("fw", "mismatches"),
        Nbr_of_mismatches_rev = pasted("rev", "mismatches"),
        stringsAsFactors = FALSE)
}

# The sites of one direction that count for on-target or off-target coverage,
# in the layout of `select_sites`: one site per primer and template (the one
# with the fewest mismatches, then the first), with the row of the primer and
# of the template.
event_sites <- function(
    events, primer.df, template.df, direction,
    mode = c("on_target", "off_target")) {
    mode <- match.arg(mode)
    rules <- attr(events, "rules")
    keep <- events$direction == direction
    # the gate of the search: a site counts only if its last base matches and it
    # binds strongly enough
    last_base_matches <- is.na(events$mismatch_3prime) |
        events$mismatch_3prime >= 2
    margin <- events$annealing_margin
    too_weak <- if (is.null(margin)) {
        rep(FALSE, nrow(events))
    } else {
        !is.na(margin) & margin < 0
    }
    counts_with_gate <- last_base_matches & !too_weak
    keep <- keep & switch(mode,
        on_target = events$status == "binds",
        off_target = !events$on_target &
            events$mismatches <= rules$allowed.mismatches &
            counts_with_gate)
    rows <- events[keep, , drop = FALSE]
    sites <- data.frame(primer = match(rows$primer, primer.df$ID),
        template = match(rows$template, template.df$ID),
        start = rows$start, end = rows$end, in_region = rows$on_target,
        mismatches = rows$mismatches, positions = rows$positions,
        mismatch_3prime = rows$mismatch_3prime,
        free_energy = rows$free_energy, stringsAsFactors = FALSE)
    ordered <- order(sites$primer, sites$template, sites$mismatches,
        sites$start)
    sites <- sites[ordered, , drop = FALSE]
    first <- !duplicated(sites[, c("primer", "template")])
    sites <- sites[first, , drop = FALSE]
    rownames(sites) <- NULL
    sites
}

# The columns of coverage from the binding events, for on-target, off-target or
# coverage: the layout of `basic_coverage_columns`.
event_coverage_columns <- function(
    events, primer.df, template.df,
    mode = c("on_target", "off_target")) {
    mode <- match.arg(mode)
    sites <- lapply(c(fw = "fw", rev = "rev"), function(direction) {
        event_sites(events, primer.df, template.df, direction, mode)
    })
    basic_coverage_columns(sites$fw, sites$rev, primer.df, template.df)
}

# The per-site values of coverage that version 1 keeps as strings, one value per
# covered template in the order of the templates: the free energy of annealing
# (the lowest of the sites of a pair), the position of the mismatch closest to
# the 3' end (Inf without one) and that all sites pass their rules.
event_value_columns <- function(events, primer.df, template.df) {
    on <- lapply(c(fw = "fw", rev = "rev"), function(direction) {
        event_sites(events, primer.df, template.df, direction, "on_target")
    })
    off <- lapply(c(fw = "fw", rev = "rev"), function(direction) {
        event_sites(events, primer.df, template.df, direction, "off_target")
    })
    sites <- rbind(on$fw, on$rev)
    both <- primer.df$Direction == "both"
    # a pair covers the templates that both of its sequences bind
    key <- paste(sites$primer, sites$template)
    count <- table(factor(key, levels = unique(key)))
    keep <- !both[sites$primer] | count[key] == 2
    sites <- sites[keep, , drop = FALSE]
    sites$mismatch_3prime[is.na(sites$mismatch_3prime)] <- Inf
    sites <- sites[order(sites$primer, sites$template), , drop = FALSE]
    by_primer <- factor(sites$primer, levels = seq_len(nrow(primer.df)))
    pasted <- function(column, f) {
        value <- tapply(sites[[column]],
            list(factor(sites$primer, levels = seq_len(nrow(primer.df))),
                factor(sites$template, levels = seq_len(nrow(template.df)))),
            f)
        vapply(seq_len(nrow(primer.df)), function(i) {
            x <- value[i, ]
            paste(x[!is.na(x)], collapse = ",")
        }, character(1))
    }
    energy <- tapply(sites$free_energy,
        list(factor(sites$primer, levels = seq_len(nrow(primer.df))),
            factor(sites$template, levels = seq_len(nrow(template.df)))), min)
    mean_energy <- vapply(seq_len(nrow(primer.df)), function(i) {
        x <- energy[i, ]
        if (all(is.na(x))) 0 else mean(x, na.rm = TRUE)
    }, numeric(1))
    n_on <- tabulate(by_primer[!duplicated(sites[, c("primer", "template")])],
        nrow(primer.df))
    n_off <- tabulate(c(off$fw$primer, off$rev$primer), nrow(primer.df))
    truths <- function(n) {
        vapply(n, function(k) paste(rep("TRUE", k), collapse = ","),
            character(1))
    }
    data.frame(annealing_DeltaG = pasted("free_energy", min),
        mean_annealing_DeltaG = mean_energy,
        T_EVAL_annealing_DeltaG = truths(n_on),
        T_off_EVAL_annealing_DeltaG = truths(n_off),
        terminal_mismatch_pos = pasted("mismatch_3prime", min),
        T_EVAL_terminal_mismatch_pos = truths(n_on),
        stringsAsFactors = FALSE)
}

# All the per-site columns of version 1 for the primers, from the binding
# events: on-target and off-target coverage and the values of the sites (the
# Basic_ columns of string matching without the rules are gone).
coverage_column_families <- function(events, primers, template.df,
    amplicon = NULL) {
    events <- covering_events(events, primers, template.df, amplicon)
    columns <- function(mode, prefix) {
        out <- event_coverage_columns(events, primers, template.df, mode)
        colnames(out) <- paste0(prefix, colnames(out))
        out
    }
    cbind(columns("on_target", ""), columns("off_target", "Off_"),
        event_value_columns(events, primers, template.df))
}
