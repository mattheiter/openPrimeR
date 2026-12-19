# Consolidation, reports and score of a design (from design_native.R, E9-34).

# Degenerate consolidation (E7-08): primers of one direction that differ at a
# few positions are replaced by their degenerate merge if the merge is within
# `max.degen` variants, covers every template that either covered, and its
# penalty (worst variant, diluted) is at most the worst of both plus
# `options$merge.delta`, and it forms no more pairs below `options$cross.dimer`
# with the other primers of the set (`others` are those of the other direction)
# than its sources did. Repeats until no pair can be merged.
design_consolidate <- function(set, direction, template.df, settings,
    max.degen, options, others = character(0), out_of_time = function() FALSE) {
    stopped <- FALSE
    column <- if (direction == "fw") "Forward" else "Reverse"
    sequences <- as.character(set[[column]])
    # `others` are oligos, tails included; the merges are of binding parts
    tail <- primer_tails(settings)[[direction]]
    merges <- list()
    penalty <- function(x) {
        penalty_from_deviations(
            primer_deviations(x, settings, tails = tail), options$alpha)
    }
    pcr <- PCR(settings)
    bad_pairs <- function(x, rest) {
        if (length(rest) == 0) {
            return(0L)
        }
        x <- as.vector(join_tail(x, tail))
        energy <- native_dimer_data(rep(x, each = length(rest)),
            rep(rest, times = length(x)), pcr,
            no.structures = TRUE
        )$DeltaG
        sum(energy < options$cross.dimer, na.rm = TRUE)
    }
    repeat {
        pairs <- merge_candidates(sequences, max.degen)
        merged <- character(ncol(pairs))
        degeneracy <- numeric(ncol(pairs))
        for (k in seq_len(ncol(pairs))) {
            merged[k] <- merge_sequences(
                sequences[pairs[1, k]],
                sequences[pairs[2, k]]
            )
            degeneracy[k] <- sequence_degeneracy(merged[k])
        }
        likely <- which(degeneracy <= max.degen)
        likely <- likely[order(degeneracy[likely], likely)]
        done <- FALSE
        for (k in likely) {
            if (out_of_time()) {
                stopped <- TRUE
                break
            }
            i <- pairs[1, k]
            j <- pairs[2, k]
            both <- c(sequences[i], sequences[j], merged[k])
            cover <- sequence_coverage(both, template.df, settings, direction)
            kept <- all(cover[3, ][cover[1, ] | cover[2, ]])
            costs <- penalty(both)
            allowed <- costs[3] <= max(costs[1:2]) + options$merge.delta
            rest <- c(as.vector(join_tail(sequences[-c(i, j)], tail)),
                others)
            quiet <- !kept || !allowed ||
                bad_pairs(both[3], rest) <= bad_pairs(both[1:2], rest)
            if (kept && allowed && quiet) {
                merges[[length(merges) + 1]] <- data.frame(
                    first = both[1],
                    second = both[2], merged = both[3],
                    degeneracy = degeneracy[k], stringsAsFactors = FALSE
                )
                sequences[i] <- merged[k]
                sequences <- sequences[-j]
                set <- set[-j, ]
                set[[column]][i] <- merged[k]
                # the columns that describe the sequence follow it
                dir <- if (column == "Forward") "fw" else "rev"
                if (paste0("Degeneracy_", dir) %in% names(set)) {
                    set[[paste0("Degeneracy_", dir)]][i] <- degeneracy[k]
                }
                if (paste0("primer_length_", dir) %in% names(set)) {
                    set[[paste0("primer_length_", dir)]][i] <-
                        nchar(merged[k])
                }
                done <- TRUE
                break
            }
        }
        if (!done || stopped) {
            break
        }
    }
    list(set = set, merges = if (length(merges) > 0) do.call(rbind, merges),
        stopped = stopped)
}

# the sites of all primers of a set, for off_target_report()
off_target_search <- function(opti, template.df, settings, cutoff,
    max.length) {
    rules <- coverage_rules(settings)
    core_off_targets(opti, template.df, rules$allowed.mismatches, rules$region,
        max.product.length = max.length, max.free.energy = cutoff,
        pcr = PCR(settings))
}

# Off-target binding of the final set: sites outside the allowed region that
# bind at the cutoff, per primer, and the number of likely products.
off_target_report <- function(opti, template.df, settings, cutoff,
    max.length = 3000, margin = 3,
    found = off_target_search(opti, template.df, settings, cutoff,
        max.length)) {
    sites <- found$sites
    partner <- is_partner(opti)
    sites$on_target <- sites$on_target & !partner[sites$primer]
    off <- sites[!sites$on_target & sites$binds, , drop = FALSE]
    ids <- as.character(opti$ID)
    count <- tabulate(off$primer, nbins = length(ids))
    strongest <- rep(NA_real_, length(ids))
    affected <- integer(length(ids))
    for (i in unique(off$primer)) {
        rows <- off[off$primer == i, , drop = FALSE]
        strongest[i] <- smallest(rows$free_energy)
        affected[i] <- length(unique(rows$template))
    }
    strongest[is.infinite(strongest)] <- NA_real_
    # of these, what can give an unintended product
    # one direction if only forward or only reverse primers are in the set
    both <- any(nzchar(as.character(opti$Forward[!partner]))) &&
        any(nzchar(as.character(opti$Reverse[!partner])))
    single <- !both
    counted <- off_target_by_primer(off_target_rows(
        off_target_table(sites, partner),
        single, max.length, cutoff
    ), nrow(template.df), margin)
    column <- function(name, empty) {
        values <- rep(empty, length(ids))
        values[counted$slot] <- counted[[name]]
        values
    }
    report <- list(
        cutoff = cutoff, sites = nrow(off), products = found$product_count,
        primers = data.frame(
            primer = ids, sites = count,
            strongest = strongest, templates = affected,
            product.templates = column("templates", 0L),
            product.strongest = column("strongest", NA_real_),
            competing.templates = column("competing", 0L),
            gap = column("gap", NA_real_),
            penalty = column("penalty", 0), stringsAsFactors = FALSE
        )
    )
    if (any(partner)) {
        report$primers$partner <- partner
    }
    report
}

# Binding of the covering events of a set: quality of the best event of every
# covered template, the share of perfect matches, the median free energy, and
# the templates that are covered only weakly.
binding_summary <- function(opti, template.df, settings, options,
    events = find_binding_events(opti, template.df, settings),
    mode = get_analysis_mode(opti)) {
    binds <- events[events$status == "binds", , drop = FALSE]
    # the quality counts the free energy at the annealing temperature, from
    # the cutoff of the primer (0) to `saturation` kcal/mol below it (1)
    quality <- binding_quality(
        -binds$annealing_margin, binds$mismatches,
        0, -options$saturation, options$mismatch.factor
    )
    best <- tapply(quality, binds$template, max)
    # a template counts as covered if the set amplifies it: in both
    # directions, with an amplicon of an allowed length
    cover <- covering_matrix(events, opti, template.df, options$amplicon,
        mode)
    covered <- colSums(cover) > 0
    names(covered) <- template.df$ID
    per_template <- rep(NA_real_, length(covered))
    per_template[match(names(best), names(covered))] <- as.numeric(best)
    per_template[!covered] <- NA_real_
    list(
        annealing = annealing_classes(
            binds, cover, opti, template.df, settings
        ),
        covered = covered, quality = per_template,
        # the templates that the set would lose without each primer
        unique = unique_coverage(cover, opti, mode),
        mean_quality = if (any(covered)) {
            mean(per_template[covered],
                na.rm = TRUE
            )
        } else {
            NA_real_
        },
        perfect = mean(binds$mismatches == 0),
        median_energy = stats::median(binds$free_energy, na.rm = TRUE),
        energy_range = if (any(!is.na(binds$free_energy))) {
            range(binds$free_energy, na.rm = TRUE)
        } else {
            c(NA_real_, NA_real_)
        },
        saturated = mean(quality >= 1),
        weak = sum(covered & per_template < options$weak, na.rm = TRUE)
    )
}

# The fraction of a site that is bound at `temperature` (C), from the free
# energy at that temperature (kcal/mol). The concentration enters as in the
# melting temperature (thal): a quarter of that of the primer, shared by the
# variants of a degenerate primer. So half of a perfect site is bound at the
# melting temperature.
fraction_bound <- function(free_energy, temperature, concentration) {
    gas_constant <- 1.9872 # cal/(mol K)
    constant <- exp(-1000 * free_energy /
        (gas_constant * convert_temperature(temperature, "K")))
    stats::plogis(log(constant * concentration / 4))
}

# How strongly a finished set binds the templates it amplifies, at the
# annealing temperature of the gate: the numbers of strong (90% bound or more)
# and medium templates (a site that binds at all is half bound or more, so
# none is weak unless the energy at 37 C counts a site that the gate rejects).
# A template takes its best primer, and with forward and reverse primers the
# weaker direction. This only counts: all reported free energies stay at
# 37 C. `events` are those that bind; `amplifying` the covering matrix.
annealing_classes <- function(events, amplifying, primer.df, template.df,
    settings) {
    if (gate_min_bound(settings) == 0) {
        return(NULL)
    }
    bound <- template_bound(events, amplifying, primer.df, template.df,
        settings)
    known <- bound[!is.na(bound)]
    class <- binding_class(known)
    list(
        temperature = gate_temperature(settings),
        strong = sum(class == "strong"),
        medium = sum(class == "medium"),
        weak = sum(class == "weak"),
        unknown = sum(colSums(amplifying) > 0) - length(known)
    )
}

# The share of each template's site that is bound at the annealing temperature:
# of the best primer that amplifies it, and with forward and reverse primers
# that of the weaker direction. NA where the set does not amplify the template,
# where the share is not known, and for all with `min_bound` 0.
template_bound <- function(events, amplifying, primer.df, template.df,
    settings) {
    result <- rep(NA_real_, nrow(template.df))
    if (gate_min_bound(settings) == 0) {
        return(result)
    }
    temperature <- gate_temperature(settings)
    row <- match(events$primer, primer.df$ID)
    column <- match(events$template, template.df$ID)
    keep <- amplifying[cbind(row, column)] & !is.na(events$annealing_margin)
    keep[is.na(keep)] <- FALSE
    if (!any(keep)) {
        return(result)
    }
    # the margin below the cutoff of the primer is RT ln(K c / (4 v)), so the
    # fraction bound follows from it
    bound <- stats::plogis(events$annealing_margin[keep] /
        (gas_constant * convert_temperature(temperature, "K")) +
        stats::qlogis(gate_min_bound(settings)))
    column <- column[keep]
    direction <- events$direction[keep]
    best <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
    # templates in rows, directions in columns; NA for a missing direction
    per_direction <- tapply(bound, list(column, direction), best)
    result[as.integer(rownames(per_direction))] <- apply(per_direction, 1, min)
    result
}

# the classes of the share bound, as design_summary() counts them
binding_class <- function(bound) {
    ifelse(bound >= 0.9, "strong", ifelse(bound >= 0.5, "medium", "weak"))

}

# Lines for the primers that still have an off-target penalty after the repair:
# the sites and the templates they reach, the templates on which an unintended
# product could compete with the intended one, and what dropping the primer
# would cost. Whether to accept them is for the user to decide (P01-10).
off_target_lines <- function(off, unique, shown = 5) {
    primers <- off$primers
    if (!is.null(primers$partner)) {
        if (length(unique) == nrow(primers)) {
            unique <- unique[!primers$partner]
        }
        primers <- primers[!primers$partner, , drop = FALSE]
    }
    if (is.null(primers) || !any(primers$penalty > 0)) {
        return(character(0))
    }
    left <- primers[primers$penalty > 0, , drop = FALSE]
    left <- left[order(-left$penalty), , drop = FALSE]
    some <- utils::head(left, shown)
    lost <- if (length(unique) == nrow(primers)) {
        unique[match(some$primer, primers$primer)]
    } else {
        rep(NA_real_, nrow(some))
    }
    lines <- c("Off-target primers that stay (the repair found no swap that",
        "  keeps the coverage and lowers the penalty)")
    lines <- c(lines, vapply(seq_len(nrow(some)), function(i) {
        x <- some[i, ]
        sprintf(paste0("  %s: %d sites down to %.1f kcal/mol on %d templates; ",
            "%d could give a product, %d where it competes with the intended ",
            "binding; templates lost if dropped: %s"),
            x$primer, x$sites, x$strongest, x$templates,
            x$product.templates, x$competing.templates,
            if (is.na(lost[i])) "unknown" else as.integer(lost[i]))
    }, character(1)))
    if (nrow(left) > shown) {
        lines <- c(lines, paste0("  and ", nrow(left) - shown,
            " more in result$report$off_target$primers"))
    }
    c(lines, paste0("  A competing site lowers the yield of the intended ",
        "amplicon; a product of another length can appear. Accept them, ",
        "relax the off-target limit, or drop the primer."))
}

# The cross dimers that stay in the final set, strongest first: the two primers
# and their free energy, the free energy of the strongest dimer in which the 3'
# end of each is paired (0 if none forms), and the templates that the set would
# lose without each. `pairs` are those of dimer_pairs(sequences), whose numbers
# are the rows of the set.
dimer_leftovers <- function(pairs, sequences, ids, unique, pcr, cutoff) {
    bad <- pairs[which(pairs$energy < cutoff), , drop = FALSE]
    bad <- bad[order(bad$energy), , drop = FALSE]
    sequences <- as.character(unlist(sequences))
    ids <- as.character(ids)
    paired <- function(first, second) {
        if (length(first) == 0) {
            return(numeric(0))
        }
        rcpp_dimer_energies(sequences[first], sequences[second],
            pcr_concentrations(pcr), 310.15, FALSE, core_threads(),
            TRUE)$free_energy
    }
    data.frame(primer_a = ids[bad$a], primer_b = ids[bad$b],
        energy = bad$energy, end_a = paired(bad$a, bad$b),
        end_b = paired(bad$b, bad$a), lost_a = unname(unique[bad$a]),
        lost_b = unname(unique[bad$b]), stringsAsFactors = FALSE)
}

# Lines of the design summary for the dimers that stay, so that a user can
# weigh each against the templates that dropping one of its primers would lose.
# A primer is warned about where the dimer with its 3' end paired is itself
# below the cutoff of the cross dimers.
dimer_lines <- function(left, cutoff, shown = 5) {
    if (is.null(left) || nrow(left) == 0) {
        return(character(0))
    }
    some <- utils::head(left, shown)
    lines <- unlist(lapply(seq_len(nrow(some)), function(i) {
        x <- some[i, ]
        energies <- c(x$end_a, x$end_b)
        extended <- which(energies < cutoff)
        warned <- sprintf(
            "    WARNING: the polymerase can extend %s in it (%.1f kcal/mol)",
            c(x$primer_a, x$primer_b)[extended], energies[extended])
        c(sprintf("  %s with %s: %.1f kcal/mol", x$primer_a, x$primer_b,
                x$energy),
            warned,
            if (is.na(x$lost_a) || is.na(x$lost_b)) {
                lost <- if (is.na(x$lost_a)) x$lost_b else x$lost_a
                sprintf(paste("    with a partner: templates lost if the",
                        "other primer is dropped: %d"), as.integer(lost))
            } else {
                sprintf(paste("    templates lost if dropped: first primer",
                        "%d, second %d"), as.integer(x$lost_a),
                    as.integer(x$lost_b))
            })
    }))
    if (nrow(left) > shown) {
        lines <- c(lines, paste0("  and ", nrow(left) - shown,
                " more in result$report$dimers$left"))
    }
    lines
}

# The score of the final set with its components (E7-09, roadmap section 4.2).
design_score <- function(opti, template.df, settings, options, binding,
    reports, dimers, off_target) {
    designed <- !is_partner(opti)
    sequences <- c(as.character(opti$Forward[designed]),
        as.character(opti$Reverse[designed]))
    tails <- rep(primer_tails(settings), each = sum(designed))
    deviations <- primer_deviations(sequences[sequences != ""], settings,
        tails = tails[sequences != ""])
    penalties <- penalty_from_deviations(deviations, options$alpha)
    extra <- c(spread = 0, dimer = 0, off_target = 0)
    spread <- opti(settings)$melting_temp_diff
    low <- smallest(opti$melting_lowest)
    high <- largest(opti$melting_highest)
    has_spread <- !is.null(spread) && "max" %in% names(spread)
    if (has_spread && is.finite(low) && is.finite(high)) {
        extra[["spread"]] <- max(0, high - low - unname(spread["max"])) / 5
    }
    worst <- smallest(dimers$energy)
    if (is.finite(worst)) {
        extra[["dimer"]] <- max(0, options$cross.dimer - worst) / 2
    }
    # without an off-target evaluation (off.target = FALSE) there is no term.
    # Partners are given: as for the primer penalties, only the primers of the
    # set count; the report still lists the sites of the partners
    off <- off_target$primers$penalty
    partner <- off_target$primers[["partner"]]
    if (!is.null(partner)) {
        off <- off[!partner %in% TRUE]
    }
    # the high end of the primers counts most, the mean of all a little
    extra[["off_target"]] <- if (length(off) > 0) {
        size_free_worst(off, 0.75)
    } else {
        0
    }
    scored <- score_primer_set(
        mean(binding$covered), penalties,
        binding$mean_quality, extra, options$alpha,
        options$lambda.set, options$kappa
    )
    scored$primer_penalties <- penalties
    scored$extra <- extra
    scored
}

# What the score of a set and of its parts (pools, P02) needs, computed once
# for all primers: binding events, off-target sites and every pair of oligos.
score_parts <- function(primer.df, template.df, settings,
    options = design_options(settings)) {
    gate <- function(code) {
        with_gate(options$gate, settings, code, options$gate.max.loop)
    }
    events <- gate(find_binding_events(primer.df, template.df, settings))
    found <- gate(off_target_search(primer.df, template.df, settings,
        options$off.target, options$off.target.length))
    # the dimers are those of the whole oligos, with the rows of their primers
    whole <- whole_oligos(primer.df, settings)
    partner <- is_partner(primer.df)
    fw <- which(!partner & whole$Forward != "")
    rev <- which(!partner & whole$Reverse != "")
    rows <- c(fw, rev, which(partner))
    oligos <- list(fw = as.character(whole$Forward[fw]),
        rev = as.character(whole$Reverse[rev]),
        partner = if (any(partner)) partner_sequences(whole)[partner])
    dimers <- dimer_pairs(oligos[lengths(oligos) > 0], PCR(settings))
    dimers$row_a <- rows[dimers$a]
    dimers$row_b <- rows[dimers$b]
    dimers <- dimers[!(dimers$owner_a == "partner" &
                dimers$owner_b == "partner"), , drop = FALSE]
    list(primers = primer.df, templates = template.df, settings = settings,
        options = options, mode = get_analysis_mode(primer.df),
        events = events, found = found, dimers = dimers)
}

# The results of the primers in the rows `rows` of score_parts(), as those of a
# set of its own. Binding, amplification and products count within them only,
# and they need the directions of the whole set to amplify.
part_results <- function(parts, rows = seq_len(nrow(parts$primers))) {
    options <- parts$options
    template.df <- parts$templates
    settings <- parts$settings
    primers <- parts$primers[rows, ]
    gate <- function(code) {
        with_gate(options$gate, settings, code, options$gate.max.loop)
    }
    events <- parts$events[parts$events$primer %in% primers$ID, , drop = FALSE]
    binding <- gate(binding_summary(primers, template.df, settings, options,
        events, parts$mode))
    found <- parts$found
    sites <- found$sites[found$sites$primer %in% rows, , drop = FALSE]
    sites$primer <- match(sites$primer, rows)
    found$sites <- sites
    off_target <- gate(off_target_report(primers, template.df, settings,
        options$off.target, options$off.target.length,
        options$off.target.margin, found))
    dimers <- parts$dimers[parts$dimers$row_a %in% rows &
            parts$dimers$row_b %in% rows, , drop = FALSE]
    list(primers = primers, binding = binding, off_target = off_target,
        dimers = dimers)
}

# The score of a given set of primers (E9-19): the components of the score of
# a design, with what a set shows by itself. `own` are the templates whose
# coverage counts.
part_score <- function(parts, results, own = seq_len(nrow(parts$templates))) {
    binding <- results$binding
    binding$covered <- binding$covered[own]
    design_score(results$primers, parts$templates, parts$settings,
        parts$options, binding, list(), results$dimers, results$off_target)
}

set_score <- function(primer.df, template.df, settings,
    options = design_options(settings),
    parts = score_parts(primer.df, template.df, settings, options)) {
    part_score(parts, part_results(parts))
}

design_progress <- function(progress, amount, detail) {
    if (is.function(progress)) {
        progress(amount, detail, "inc")
    }
    invisible()
}

# Why templates stay uncovered and what could be changed (E7-07): the first
# of these that applies to a template. Only the uncovered templates are
# searched, with all candidates, with and without the free energy gate.
design_explain <- function(prep, uncovered, template.df, options) {
    if (length(uncovered) == 0 || is.null(prep$templates)) {
        return(NULL)
    }
    sequences <- prep$sequences
    present <- which(sequences != "")
    chosen <- template.df[uncovered, ]
    direction <- prep$direction
    coding <- NULL
    if (!is.null(prep$coding)) {
        coding <- template_coding(chosen, direction)
    }
    named <- stats::setNames(sequences[present], paste0("c", present))
    texts <- stats::setNames(as.character(chosen$Sequence), chosen$ID)
    sites <- function(gate) {
        bounds <- anchor_bounds(chosen, direction)
        core_binding_sites(named, texts, bounds$start, bounds$end, direction,
            as.integer(prep$mismatches), prep$region,
            coding = coding,
            gate = gate
        )$sites
    }
    concentrations <- pcr_concentrations(PCR(prep$settings))
    on <- list(cutoff = options$gate, concentrations = concentrations,
        max_loop = options$gate.max.loop,
        temperature = convert_temperature(options$gate.temperature, "K"),
        per_variant = options$gate.per.variant)
    gated <- sites(on)
    free <- sites(list(cutoff = NA_real_, concentrations = numeric(7),
        temperature = 310.15, per_variant = 0))
    in_region <- function(x) x[x$in_region, , drop = FALSE]
    gated <- in_region(gated)
    free <- in_region(free)
    candidate <- function(rows) present[rows$primer]
    reason <- character(length(uncovered))
    detail <- character(length(uncovered))
    advice <- character(length(uncovered))
    for (k in seq_along(uncovered)) {
        with_gate <- candidate(gated[gated$template == k, , drop = FALSE])
        without <- candidate(free[free$template == k, , drop = FALSE])
        passed <- with_gate[is.na(prep$failed[with_gate])]
        if (length(passed) > 0) {
            reason[k] <- "not selected"
            advice[k] <- "allow more primers or lower the required coverage"
        } else if (length(with_gate) > 0) {
            reason[k] <- "rejected by a limit"
            limits <- sort(table(prep$failed[with_gate]), decreasing = TRUE)
            detail[k] <- names(limits)[1]
            advice[k] <- paste("relax the limit", names(limits)[1])
        } else if (length(without) > 0) {
            reason[k] <- "binding too weak"
            detail[k] <- paste(length(without), "candidates bind weakly")
            advice[k] <- "lower the free energy cutoff for coverage"
        } else {
            reason[k] <- "no candidate binds"
            advice[k] <- paste(
                "allow more mismatches or widen the binding",
                "region"
            )
        }
    }
    data.frame(
        template = as.character(template.df$ID[uncovered]),
        reason = reason, detail = detail, advice = advice,
        stringsAsFactors = FALSE
    )
}

#' Summary of a Design
#'
#' Writes what a design says about itself in four sections, with one value per
#' line and the same lines for every design: the score; the coverage (templates
#' covered and not covered, and how strongly they bind); the primer set (the
#' number of primers of each direction and the melting temperatures); and the
#' quality (perfect matches, free energy, cross dimers, off-target sites). A
#' value that was not evaluated reads \code{not checked}. Details follow only
#' where there is something to say: cross dimers that stay, templates that stay
#' uncovered and why, merges, and primers that unintended products compete for.
#' How the coverage grows with the set size is shown by
#' \code{\link{plot_primer_subsets}}.
#'
#' The number of primers of a direction is followed by what any set of the
#' candidates needs at least, or by the note that no smaller set covers the
#' same templates.
#'
#' The binding is reported once: the line counts the covered templates
#' by how much of their binding sites is bound at the annealing temperature of
#' the set: \code{strong} at
#' 90\% or more, \code{weak} below 50\%, \code{medium} in between. The
#' annealing temperature is \code{annealing_temp} of the PCR settings, or else
#' 5 degrees Celsius below the lowest melting temperature of the primers. A
#' template takes its best primer; with forward and reverse primers, the weaker
#' direction. Since sets differ in annealing temperature, the same free energy
#' can fall in different classes. The second line gives the share of perfect
#' matches and the median and range of the free energy of the binding sites;
#' everything else, coverage included, is judged at 37 degrees Celsius.
#'
#' Binding is searched only in the templates, which the line on what is
#' outside them says: whether a primer binds in the rest of a genome or
#' transcriptome is not checked. The vignette of the package shows how to check
#' that with BLAST.
#'
#' A cross dimer that the design could not repair is listed with its two
#' primers, its free energy and the templates that the set would lose without
#' each of them; whether to drop one is for the user to decide. A polymerase
#' adds bases only to the last (3') base of a primer. Where that base can pair
#' with the other primer in a structure below \code{cross_dimer_cutoff}, a
#' warning names the primer: such a dimer can be extended into a short product,
#' which is amplified and uses up primer. A weaker structure with a paired 3'
#' end raises no warning; its free energy is in
#' \code{result$report$dimers$left} (\code{end_a}, \code{end_b}).
#'
#' @param result The result of \code{\link{design_primers}}.
#' @param quiet Whether the lines are only returned, as a character vector.
#' @return With \code{quiet = TRUE} the lines of text; otherwise, invisibly, an
#' object of class \code{design_summary}: a list with the elements \code{score},
#' \code{coverage}, \code{primers} and \code{quality} (the numbers of the
#' sections) and \code{lines}.
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' result <- design_primers(template.df[1:20, ], "fw", settings)
#' design_summary(result)
design_summary <- function(result, quiet = FALSE) {
    sections <- summary_sections(result)
    lines <- summary_lines(sections)
    if (!quiet) {
        writeLines(lines)
        return(invisible(structure(c(sections, list(lines = lines)),
            class = "design_summary")))
    }
    lines
}

#' @export
print.design_summary <- function(x, ...) {
    writeLines(x$lines)
    invisible(x)
}

# The numbers of the design summary, one element per section.
summary_sections <- function(result) {
    report <- result$report
    directions <- intersect(c("fw", "rev"), names(report))
    binding <- report$binding
    one <- report[[directions[1]]]
    total <- if (!is.null(binding$covered)) {
        length(binding$covered)
    } else if (!is.null(one$coverable)) {
        one$coverable + one$unreachable
    } else {
        NA_integer_
    }
    # covered: by both directions with an allowed amplicon if the binding is
    # known, and else as the selection counted it
    covered <- if (!is.null(binding$covered)) {
        sum(binding$covered)
    } else {
        missing <- lapply(report[directions], function(x) x$uncovered)
        total - length(Reduce(union, missing))
    }
    unique <- binding$unique
    primers <- lapply(c(fw = "fw", rev = "rev"), function(direction) {
        x <- report[[direction]]
        if (is.null(x)) {
            return(NULL)
        }
        list(
            size = if (!is.null(x$final_size)) x$final_size else x$size,
            selected = x$size, lower_bound = x$lower_bound,
            minimal = x$lower_bound >= x$size, window = x$window,
            merged = if (!is.null(x$merged)) nrow(x$merged),
            explanation = x$explanation
        )
    })
    list(
        score = if (!is.null(result$score)) result$score$score,
        coverage = list(
            covered = covered, total = total,
            not_covered = total - covered, binding = binding$annealing
        ),
        primers = primers, unique = unique, timeout = report$timeout,
        partners = report$partners, tails = report$tails,
        pools = result$pools,
        quality = list(
            perfect = binding$perfect, median_energy = binding$median_energy,
            energy_range = binding$energy_range,
            dimers = report$dimers, off_target = report$off_target
        )
    )
}

# The text of the design summary: sections with one value per line, the same
# lines for every design; what was not evaluated reads "not checked".
summary_lines <- function(sections) {
    row <- function(name, value) paste0("  ", format(name, width = 26), value)
    na_dash <- function(x) if (is.null(x)) "-" else x
    out <- character(0)
    add <- function(...) out <<- c(out, ...)
    add("Design summary")
    if (!is.null(sections$timeout)) {
        add(strwrap(timeout_text(sections$timeout), 76, prefix = "  "))
    }
    add(row("Score", if (is.null(sections$score)) {
        "not computed"
    } else {
        sprintf("%.1f of 100", sections$score)
    }))
    cov <- sections$coverage
    add("", "Coverage")
    add(row("Templates covered", if (is.na(cov$covered)) {
        "not computed"
    } else {
        sprintf("%d of %d", cov$covered, cov$total)
    }))
    add(row("Not covered", if (is.na(cov$not_covered)) {
        "-"
    } else {
        cov$not_covered
    }))
    classes <- cov$binding
    add(row(
        if (is.null(classes)) {
            "Binding"
        } else {
            sprintf("Binding at %s \u00b0C", format(round(classes$temperature)))
        },
        if (is.null(classes)) {
            "not checked"
        } else {
            paste(c(
                if (classes$strong > 0) paste(classes$strong, "strong"),
                if (classes$medium > 0) paste(classes$medium, "medium"),
                if (classes$weak > 0) paste(classes$weak, "weak"),
                if (classes$unknown > 0) paste(classes$unknown, "not computed")
            ), collapse = ", ")
        }
    ))
    add("", "Primer set")
    for (direction in c("fw", "rev")) {
        x <- sections$primers[[direction]]
        add(row(
            paste(if (direction == "fw") "Forward" else "Reverse", "primers"),
            if (is.null(x)) {
                "-"
            } else {
                if (!is.null(x$selected) && x$selected != x$size) {
                    # merged into degenerate primers: the set is smaller than
                    # the selection
                    sprintf("%d   (%d selected before merging into degenerate primers)",
                        x$size, x$selected)
                } else {
                    sprintf("%d   (%s)", x$size, if (x$minimal) {
                        "no smaller set covers these templates"
                    } else {
                        paste("no set can have fewer than", x$lower_bound)
                    })
                }
            }
        ))
    }
    ids <- sections$partners$ids
    if (length(ids) > 0) {
        add(row("Partner primers", sprintf("%d   (%s)", length(ids),
            paste(ids, collapse = ", "))))
    }
    if (!is.null(sections$tails)) {
        add(row("5' tails", sections$tails))
    }
    if (!is.null(sections$pools)) {
        add(row("Pools", pools_line(sections$pools)))
    }
    windows <- vapply(c("fw", "rev"), function(direction) {
        w <- sections$primers[[direction]]$window
        if (is.null(w)) "" else sprintf("%s to %s", w$from, w$to)
    }, "")
    names(windows) <- c("forward", "reverse")
    windows <- windows[windows != ""]
    add(row("Melting temperature", if (length(windows) == 0) {
        "not checked"
    } else if (length(unique(windows)) == 1 || length(windows) == 1) {
        sprintf("%s \u00b0C", windows[[1]])
    } else {
        sprintf("%s \u00b0C", paste(names(windows), windows, collapse = ", "))
    }))
    q <- sections$quality
    add("", "Quality")
    add(row("Perfect matches", if (is.null(q$perfect)) {
        "not checked"
    } else {
        sprintf("%d%%", round(100 * q$perfect))
    }))
    add(row("Free energy at 37 \u00b0C", if (is.null(q$median_energy)) {
        "not checked"
    } else {
        sprintf(
            "median %.1f, range %.1f to %.1f kcal/mol", q$median_energy,
            q$energy_range[1], q$energy_range[2]
        )
    }))
    d <- q$dimers
    add(row("Cross dimers", if (is.null(d$final)) {
        "not checked"
    } else {
        sprintf(
            "%d below %s kcal/mol (%d before repair)", d$final, d$cutoff,
            d$before
        )
    }))
    o <- q$off_target
    add(row("Off-target sites", if (is.null(o)) {
        "not checked"
    } else {
        sprintf(
            "%d binding at %s kcal/mol, %d likely products", o$sites, o$cutoff,
            o$products
        )
    }))
    add(row("Outside the templates", "not checked for binding"))
    # details, only where there is something to say
    details <- c(partner_assumption(ids),
        if (length(sections$partners$notes) > 0) {
            paste0("WARNING: ", sections$partners$notes)
        })
    if (!is.null(d$partners) && nrow(d$partners) > 0) {
        details <- c(details, sprintf(
            "Dimer of the partners %s and %s: %.1f kcal/mol, not repaired",
            d$partners$primer_a, d$partners$primer_b, d$partners$energy))
    }
    if (!is.null(d) && !is.null(d$left) && nrow(d$left) > 0) {
        details <- c(details, "Cross dimers that stay",
            dimer_lines(d$left, d$cutoff))
    }
    for (direction in c("fw", "rev")) {
        x <- sections$primers[[direction]]
        if (!is.null(x$explanation)) {
            reasons <- table(x$explanation$reason)
            details <- c(details, sprintf(
                "Templates not covered by the %s primers",
                if (direction == "fw") "forward" else "reverse"
            ), paste0("  ", paste(names(reasons), reasons, sep = " = ",
                collapse = ", ")), paste0("  What could be changed: ",
                paste(unique(x$explanation$advice), collapse = "; ")))
        }
        if (!is.null(x$merged)) {
            details <- c(details, sprintf(
                "%s primers merged into degenerate primers: %d",
                if (direction == "fw") "Forward" else "Reverse", x$merged
            ))
        }
    }
    repair <- o$repair
    if (!is.null(repair) && repair$flagged.before > 0) {
        details <- c(details, sprintf(
            "Primers that unintended products compete for: %d (%d before repair)",
            repair$flagged.after, repair$flagged.before
        ))
    }
    details <- c(details, off_target_lines(o, sections$unique))
    if (length(details) > 0) {
        add("", "Details", paste0("  ", details))
    }
    out
}

# what the design says about itself: sizes, bound, subsets and what is left
design_report <- function(prep, found, template.df, window = NULL) {
    report <- list(
        direction = prep$direction, candidates = prep$n.candidates,
        allowed = length(prep$allowed), rejected = prep$rejected,
        window = window
    )
    if (is.null(found)) {
        report$uncovered <- seq_len(nrow(template.df))
        report$stop <- "no_candidate"
        return(report)
    }
    report$stop <- found$stop
    report$size <- length(found$set)
    report$greedy_size <- found$greedy_size
    report$coverage_curve <- found$curve
    report$coverable <- found$coverable
    report$lower_bound <- found$lower_bound
    report$uncovered <- which(!found$covered)
    report$unreachable <- nrow(template.df) - found$coverable
    report$subsets <- data.frame(
        size = found$subset_size,
        covered = found$subset_covered, exact = found$subset_exact
    )
    report$subset_members <- found$subset_members
    report$local <- c(
        iterations = found$local_iterations,
        improvements = found$local_improvements, dropped = found$local_dropped,
        swaps = found$local_swaps
    )
    report
}

# what is said about a set that was selected with a lower weight of the binding
# quality; `found$first_size` is NA if only the coverage was ever selected for
large_set_note <- function(found, beta) {
    note <- paste0("The set is large, so coverage counts more than binding ",
        "strength (beta lowered from ", signif(beta, 3), " to ",
        signif(found$beta, 3), "): ", length(found$set), " primers cover ",
        sum(found$covered), " templates")
    if (is.na(found$first_size)) {
        return(paste0(note, "."))
    }
    paste0(note, ", instead of ", found$first_size, " primers covering ",
        found$first_covered, ".")
}

#' Design of Primers on the Core
#'
#' @param template.df,mode.directionality,settings,required.cvg,timeout
#' @param max.degen
#' As of \code{\link{design_primers}}.
#' @param primer.df Candidates to start from, or \code{NULL} to create them.
#' @param sample.name Name of the run.
#' @param max.primers Largest number of primers per direction, 0 for none.
#' @return As \code{\link{design_primers}}.
#' @keywords internal
design_primers_native <- function(template.df, mode.directionality, settings,
    required.cvg, timeout, max.degen, primer.df = NULL, sample.name = "",
    max.primers = 0, cluster.mismatches = 2, options = design_options(),
    progress = NULL, partners = NULL) {
    left <- design_deadline(timeout)
    steps <- design_steps(left)
    out_of_time <- function() {
        tryCatch({
            left("merging of primers")
            FALSE
        }, error = function(e) is_timeout(e))
    }
    directions <- if (mode.directionality == "both") {
        c("fw", "rev")
    } else {
        mode.directionality
    }
    lengths <- filters(settings)$primer_length
    region <- conOptions(settings)$allowed_region_definition
    preps <- list()
    for (direction in directions) {
        candidates <- primer.df
        if (length(candidates) != 0) {
            column <- if (direction == "fw") "Forward" else "Reverse"
            candidates <- candidates[candidates[[column]] != "", ]
        } else {
            design_progress(progress, 0.1, paste("Candidates:", direction))
            left("candidates")
            candidates <- get_initial_primers(sample.name, template.df, lengths,
                direction, region,
                max.degen = max.degen,
                cluster.mismatches = cluster.mismatches
            )
        }
        preps[[direction]] <- design_prepare(
            template.df, direction,
            candidates, settings, left("limits of the candidates"), options
        )
        say(
            "Candidates for ", direction_label(direction), " primers: ",
            NROW(candidates), " found, ",
            length(preps[[direction]]$allowed), " within the limits ",
            "of the settings."
        )
        # fail before the other direction is prepared
        check_coverage_size(
            length(preps[[direction]]$allowed),
            nrow(template.df)
        )
    }
    usable <- vapply(preps, function(p) length(p$allowed) > 0, logical(1))
    if (!any(usable)) {
        rejected <- unlist(lapply(preps, function(p) {
            stats::setNames(as.integer(p$rejected), names(p$rejected))
        }))
        counts <- tapply(rejected, names(rejected), sum)
        why <- if (length(counts) > 0) {
            paste0(
                " Candidates rejected by: ",
                paste(names(counts), counts, sep = " = ", collapse = ", "), "."
            )
        } else {
            ""
        }
        warning("No primers could be designed with the current settings.",
            why,
            call. = FALSE
        )
        return(NULL)
    }
    if (!all(usable)) {
        # half of the request cannot be met: say so, with the reasons
        lost <- names(usable)[!usable]
        reasons <- table(unlist(lapply(preps[lost], function(p) {
            p$failed[!is.na(p$failed)]
        })))
        names_of <- ifelse(lost == "fw", "forward", "reverse")
        why <- if (length(reasons) > 0) {
            counts <- paste(names(reasons), reasons, sep = " = ",
                collapse = ", ")
            paste0(" Candidates rejected by: ", counts, ".")
        }
        warning("No ", paste(names_of, collapse = " or "), " primers can be ",
            "designed within the limits of the settings: the design has only ",
            "the other direction.", why, call. = FALSE)
    }
    # also on an error or an interrupt
    on.exit(design_release(preps), add = TRUE)
    gate <- function(code) {
        with_gate(options$gate, settings, code, options$gate.max.loop)
    }
    run_gated <- function(p, windows, universe,
        iterations = options$local.iterations, prior = 0L) {
        run <- function() {
            design_run(
                p, required.cvg, max.primers, left("selection"), options,
                windows, universe, iterations, prior
            )
        }
        gate(run())
    }
    # one melting window for the whole set; the best covers most templates,
    # lies most inside the target range, and has the fewest primers
    windows <- design_windows(preps[usable], settings)
    window <- NULL
    explored <- NULL
    if (!is.null(windows)) {
        design_progress(progress, 0.1, "Melting temperature windows")
        n_windows <- nrow(windows)
        explore <- function(p) run_gated(p, windows, NULL, 0L)
        explored <- lapply(preps[usable], explore)
        best <- design_best_window(explored, nrow(windows), windows,
            constraints(settings)$melting_temp_range)
        window <- windows[best, ]
        windows <- windows[best, , drop = FALSE]
        say(
            "Melting temperatures of the set: ", window$from, " to ",
            window$to, " C (best of ", n_windows, " windows)."
        )
    }
    state <- list(preps = list(), founds = list(), universes = list())
    if (!is.null(partners)) {
        state$partners <- list(sequences = partner_sequences(partners),
            oligos = partner_sequences(whole_oligos(partners, settings)),
            reverse = partners$Direction == "rev")
    }
    universe <- NULL
    reach <- NULL
    if (mode.directionality == "both") {
        reach <- amplicon_reach(template.df, options$amplicon, lengths[1])
        if (!all(reach$reachable)) {
            universe <- reach$reachable
            say(
                sum(!reach$reachable), " templates cannot give an ",
                "amplicon of ", amplicon_text(options$amplicon),
                " and are not designed for."
            )
            bad <- utils::head(which(!reach$reachable), 3)
            shown <- paste0(reach$template[bad], " (", reach$shortest[bad],
                " to ", reach$longest[bad], " bp)",
                collapse = ", "
            )
            report_reach <- if (any(reach$reachable)) warning else stop
            report_reach(sum(!reach$reachable), " templates cannot give an ",
                "amplicon within the allowed lengths (",
                amplicon_text(options$amplicon), "), for example ", shown,
                ". Raise 'amplicon_max' in the settings ",
                "(a long PCR needs a suitable polymerase) or change the ",
                "binding regions. Templates out of reach stay uncovered.",
                call. = FALSE
            )
        }
    }
    for (direction in directions[usable]) {
        design_progress(progress, 0.2, paste("Design:", direction))
        prep <- preps[[direction]]
        prior <- length(state$founds[[setdiff(c("fw", "rev"), direction)]]$set)
        select <- function() {
            run_gated(prep, windows, universe, prior = prior)[[1]]
        }
        found <- if (is.null(explored)) {
            select()
        } else {
            # the set of the search for the melting window is there already
            steps$run("final selection", select(), explored[[direction]][[best]])
        }
        if (found$beta < options$beta) {
            say(large_set_note(found, options$beta))
        }
        state$preps[[direction]] <- prep
        state$founds[[direction]] <- found
        state$universes[direction] <- list(universe)
        if (mode.directionality == "both" && direction == "fw") {
            # the reverse primers serve the templates the forward ones cover
            universe <- found$covered
        }
        reach_note <- if (found$coverable < nrow(template.df)) {
            paste0(" Only ", found$coverable, " can be reached by the ",
                "candidates.")
        } else {
            ""
        }
        say(
            "The ", direction_label(direction), " set has ",
            length(found$set), if (length(found$set) == 1) " primer" else
                " primers", "; they cover ",
            sum(found$covered), " of ", nrow(template.df), " templates.",
            reach_note
        )
    }
    if (all(c("fw", "rev") %in% names(state$founds))) {
        state <- steps$run("pair repair",
            design_repair_pairs(state, run_gated, windows), state)
    }
    design_progress(progress, 0.1, "Cross dimers")
    state <- steps$run("cross dimer repair", design_repair_dimers(
        state, windows, options, PCR(settings),
        left
    ), state)
    if (options$check.off.target) {
        design_progress(progress, 0.05, "Off-target binding")
        state <- steps$run("off-target repair", design_repair_off_target(
            state, template.df, settings, window,
            options, left
        ), state)
        if (isTRUE(state$off.target$flagged.before > 0)) {
            say(
                "Off-target binding: ", state$off.target$flagged.before,
                " primers have competing off-target sites (",
                state$off.target$flagged.after, " left after repair)."
            )
        }
    }
    # the pairs are only for the repairs
    state$pairs <- NULL
    # no more selections: free the coverage before the final checks
    design_release(preps)
    if (isTRUE(state$dimers$before > 0)) {
        repaired <- if (options$repair.dimers) {
            paste0(state$dimers$after, " left after repair")
        } else {
            "not repaired"
        }
        say(
            "Cross dimers: ", state$dimers$before, " primer pairs bind ",
            "below ", options$cross.dimer, " kcal/mol (", repaired, ")."
        )
    }
    chosen <- list()
    reports <- list()
    reports$amplicon_reach <- reach
    for (direction in names(state$founds)) {
        prep <- state$preps[[direction]]
        found <- state$founds[[direction]]
        reports[[direction]] <- design_report(
            prep, found, template.df,
            window
        )
        missing <- reports[[direction]]$uncovered
        explain <- function() {
            design_explain(prep, missing, template.df, options)
        }
        reports[[direction]]$explanation <- steps$run(
            "reasons of uncovered templates", gate(explain())
        )
        chosen[[direction]] <- drop_candidate_levels(
            prep$candidates[prep$allowed[found$set], ]
        )
    }
    reports$dimers <- state$dimers
    for (direction in names(chosen)) {
        other <- setdiff(names(chosen), direction)
        beside <- state$partners$oligos
        if (length(other) == 1) {
            column <- if (other == "fw") "Forward" else "Reverse"
            beside <- c(as.vector(join_tail(
                as.character(chosen[[other]][[column]]),
                primer_tails(settings)[[other]])), beside)
        }
        consolidate <- function() {
            design_consolidate(
                chosen[[direction]], direction, template.df,
                settings, max.degen, options, beside, out_of_time
            )
        }
        merging <- steps$run("merging of primers", gate(consolidate()),
            list(set = chosen[[direction]]))
        if (isTRUE(merging$stopped)) {
            steps$skip("merging of primers")
        }
        reports[[direction]]$merged <- merging$merges
        if (!is.null(merging$merges)) {
            say(
                nrow(merging$merges), " ", direction,
                " primers merged into degenerate primers."
            )
        }
        chosen[[direction]] <- merging$set
        # the size of the set that is returned (the selection may be larger)
        reports[[direction]]$final_size <- nrow(merging$set)
    }
    if (isTRUE(state$repaired)) {
        reports$fw$repaired <- TRUE
    }
    design_progress(progress, 0.1, "Final checks")
    chosen <- lapply(chosen, readable_names, template.df)
    opti <- add_partners(Reduce(my_rbind, chosen), partners)
    opti <- steps$run("evaluation of the set",
        gate(check_constraints(opti, template.df, settings)), opti)
    off_target <- function() {
        off_target_report(
            opti, template.df, settings, options$off.target,
            options$off.target.length, options$off.target.margin
        )
    }
    if (options$check.off.target) {
        reports$off_target <- steps$run("off-target sites",
            gate(off_target()))
        if (!is.null(reports$off_target)) {
            reports$off_target$repair <- state$off.target
        }
        if (isTRUE(reports$off_target$sites > 0)) {
            say(
                "Off-target sites in the final set (binding at ",
                options$off.target, " kcal/mol or stronger): ",
                reports$off_target$sites, "."
            )
        }
    }
    ordered <- lapply(names(chosen), function(d) {
        column <- if (d == "fw") "Forward" else "Reverse"
        as.vector(join_tail(as.character(chosen[[d]][[column]]),
            primer_tails(settings)[[d]]))
    })
    names(ordered) <- names(chosen)
    if (!is.null(partners)) {
        ordered$partner <- state$partners$oligos
    }
    summary_of <- function() {
        binding_summary(opti, template.df, settings, options)
    }
    binding <- steps$run("binding strength", gate(summary_of()))
    shown <- c("mean_quality", "perfect", "median_energy", "energy_range",
        "saturated", "weak", "annealing", "covered", "unique")
    reports$binding <- binding[shown]
    final_score <- function() {
        final <- dimer_pairs(ordered, PCR(settings))
        dimers <- state$dimers
        # pairs of two partners cannot be repaired: reported on their own
        fixed <- final$owner_a == "partner" & final$owner_b == "partner"
        if (any(fixed)) {
            dimers$partners <- dimer_leftovers(final[fixed, ], ordered,
                opti$ID, binding$unique, PCR(settings), options$cross.dimer)
            final <- final[!fixed, , drop = FALSE]
        }
        dimers$final <- sum(final$energy < options$cross.dimer, na.rm = TRUE)
        unique <- binding$unique
        unique[is_partner(opti)] <- NA
        dimers$left <- dimer_leftovers(final, ordered, opti$ID,
            unique, PCR(settings), options$cross.dimer)
        reports$dimers <- dimers
        list(dimers = dimers, score = design_score(
            opti, template.df, settings, options, binding,
            reports, final, reports$off_target
        ))
    }
    scored <- steps$run("cross dimers and score of the set", final_score())
    if (!is.null(scored)) {
        reports$dimers <- scored$dimers
        reports$score <- scored$score
    }
    pairs <- NULL
    if (!is.null(chosen$fw) && !is.null(chosen$rev)) {
        measure <- function() {
            amplicon_report(opti, template.df, settings, options$amplicon)
        }
        pairs <- steps$run("amplicon lengths", gate(measure()))
    }
    if (!is.null(pairs)) {
        both <- pairs$forward & pairs$reverse
        say(
            sum(both), " templates are covered by both directions; ",
            sum(both & pairs$amplicon_ok), " of them give an amplicon of ",
            amplicon_text(options$amplicon), "."
        )
        if (any(both & !pairs$amplicon_ok)) {
            warning(sum(both & !pairs$amplicon_ok), " templates are covered ",
                "by both directions but not within the allowed amplicon ",
                "length.",
                call. = FALSE
            )
        }
        reports$pairs <- pairs
    }
    evaluated <- !"evaluation of the set" %in% steps$skipped()
    if (evaluated) {
        opti <- steps$run("annotation of the set",
            update.opti.results(opti, settings, template.df), opti)
    }
    if (evaluated && nrow(opti) > 0 && is.null(evaluation_state(opti))) {
        attr(opti, "evaluation") <- lazy_evaluation(
            opti, template.df,
            settings
        )
    }
    pools <- NULL
    if (evaluated && nrow(opti) > options$max.per.reaction) {
        divide <- function() {
            pools_of_set(opti, template.df, settings, options$max.per.reaction,
                left("division into pools"))
        }
        pools <- steps$run("division into pools", divide())
        warning(large_set_text(nrow(opti), options$max.per.reaction, pools),
            call. = FALSE)
        if (!is.null(pools)) {
            report_pools(pools, length(unique(template.df$Group)) > 1)
            # for the report and the order table
            attr(opti, "pools") <- pools
        }
    }
    if (length(steps$skipped()) > 0) {
        reports$timeout <- list(seconds = timeout, skipped = steps$skipped())
        warning(timeout_text(reports$timeout), call. = FALSE)
    }
    opti <- strip_internal_columns(opti)
    if (!is.null(partners)) {
        events <- find_binding_events(opti[is_partner(opti), ], template.df,
            settings)
        reports$partners <- list(
            ids = as.character(partners$ID),
            notes = c(partner_melting_note(opti, settings),
                partner_binding_note(partner_table(
                    opti[is_partner(opti), ], events, settings))))
        say(partner_assumption(reports$partners$ids))
    }
    if (has_tails(primer_tails(settings))) {
        reports$tails <- tail_text(primer_tails(settings))
    }
    used <- stats::setNames(
        rep(list(settings), length(directions)),
        directions
    )
    result <- list(
        opti = opti, used_constraints = used, all_results = list(opti),
        all_used_constraints = list(settings), filtered = reports,
        report = reports, score = reports$score
    )
    result$pools <- pools
    result
}

# the pools in one line of the summary
pools_line <- function(pools) {
    sprintf("%d of up to %d primers, mean score %.0f (%.0f to %.0f), see x$pools",
        nrow(pools$pools), pools$limit, pools$score[["mean"]],
        pools$score[["min"]], pools$score[["max"]])
}

# the warning about a set that is too large for one reaction
large_set_text <- function(n, limit, pools) {
    paste0("The set has ", n, " primers, more than the ", limit,
        " of one reaction (max_primers_per_reaction)", if (is.null(pools)) {
            ", and was not divided into pools."
        } else {
            paste0(": it is also divided into ", nrow(pools$pools),
                " pools, see pool_summary() or x$pools.")
        })
}

# Readable names for designed primers (ticket E11-11): group or template,
# direction and a number, as in IGHV7-1_fw_01. The candidates are named by
# their origin ("4-2|HV1|42:59|_fw"); the origin goes to the columns
# Origin_Template, Origin_Start and Origin_End.
readable_names <- function(set, template.df) {
    if (is.null(set) || nrow(set) == 0) {
        return(set)
    }
    old <- as.character(set$ID)
    pattern <- "^([0-9]+)-[0-9]+\\|[^|]*\\|([0-9]+):([0-9]+)\\|_(fw|rev)$"
    if (!all(grepl(pattern, old))) {
        return(set)
    }
    index <- as.integer(sub(pattern, "\\1", old))
    start <- as.integer(sub(pattern, "\\2", old))
    end <- as.integer(sub(pattern, "\\3", old))
    direction <- sub(pattern, "\\4", old)
    if (any(index > nrow(template.df))) {
        return(set)
    }
    # the group names the primers if there are several groups
    several <- length(unique(template.df$Group)) > 1
    source <- as.character(if (several) template.df$Group else template.df$ID)
    base <- gsub("^-+|-+$", "", gsub("[^A-Za-z0-9._-]+", "-", source[index]))
    base[base == ""] <- "primer"
    key <- paste(base, direction)
    ordered <- order(index, start, end)
    number <- integer(length(old))
    number[ordered] <- stats::ave(seq_along(old), key[ordered], FUN = seq_along)
    width <- max(2, nchar(max(number)))
    new <- sprintf("%s_%s_%0*d", base, direction, width, number)
    set$Origin_Template <- as.character(template.df$ID)[index]
    set$Origin_Start <- start
    set$Origin_End <- end
    set$ID <- factor(new, levels = unique(new))
    set
}

# what a design that ran out of time did not do
timeout_text <- function(timeout) {
    text <- paste0("The timeout of ", timeout$seconds, " seconds was reached ",
        "after the primers were selected. The set is complete, but these ",
        "steps were skipped: ", paste(timeout$skipped, collapse = ", "), ".")
    if ("evaluation of the set" %in% timeout$skipped) {
        text <- paste(text, "Evaluate the set with check_constraints().")
    }
    text
}

# "fw" and "rev" in words, for messages
direction_label <- function(direction) {
    c(fw = "forward", rev = "reverse")[[direction]]
}
