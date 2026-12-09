# Design on the core (ticket E7-09): candidates, hard limits, penalties, the
# coverage with the free energy gate, greedy selection and local search, and
# the report of what the design can reach. Forward and reverse primers go
# through the same function.

#' Provisional Defaults of the Design
#'
#' \code{lambda} is the strictness of the penalty, \code{beta} the weight of the
#' binding quality, \code{alpha} the weight of the worst deviation of a primer,
#' \code{gate} the free energy cutoff of the coverage in kcal/mol at 37 degrees
#' Celsius, \code{saturation} the free energy from which the binding quality is
#' 1. \code{amplicon} is the allowed length of the amplicon (bp; \code{Inf}
#' as the longest one when \code{amplicon_max} is empty). \code{beta}
#' (2) and \code{lambda} (0.3) are set from designs on antibody leaders, and
#' checked on other template sets; there is no lab data, so all are
#' provisional. \code{cross.dimer} is the free energy (kcal/mol, 37
#' degrees Celsius) below which a pair of primers of the set is repaired,
#' \code{cross.dimer.outer} the one a swap may never introduce, and
#' \code{repair.candidates} the largest number of replacements tried for one
#' primer. \code{repair.dimers} is whether pairs are repaired at all.
#' \code{weight.from} and \code{weight.to} are the numbers of primers at which
#' the selection starts to weigh coverage more than binding strength, and at
#' which it weighs coverage only (see \code{design_run}).
#' \code{merge.delta} how much worse (in tolerance units of the penalty) a
#' degenerate merge of primers may be than the worst of them. \code{off.target}
#' is the free energy (kcal/mol, 37 degrees Celsius) from which a site outside
#' the allowed region counts as off-target binding, \code{off.target.length}
#' the longest product considered, \code{repair.off.target} whether primers are
#' replaced for it, \code{off.target.candidates} the number of replacements
#' tried for one primer, \code{weak} the binding
#' quality below which a covered template counts as weakly covered, and
#' \code{lambda.set}, \code{kappa} and \code{gamma} are the weights of the set
#' score (\code{\link{score_primer_set}}).
#'
#' These values are settings (ticket E9-19). The gate is the maximum of the
#' coverage constraint \code{annealing_DeltaG}, and the others are options of
#' the settings (see \code{\link{ConstraintOptions}}); what a settings object
#' does not name takes the default.
#'
#' @param settings A \code{DesignSettings} object, or \code{NULL} for the
#' defaults.
#' @return A named list.
#' @keywords internal
design_options <- function(settings = NULL) {
    options <- list(lambda = 0.3, beta = 2, alpha = 0.5,
        gate = default_gate, saturation = -15,
        mismatch.factor = 0.5, local.iterations = 100L, seed = 1L,
        exact.limit = 20L, warn.size = 20L, amplicon = c(70L, 5000L),
        weight.from = 30L, weight.to = 50L,
        cross.dimer = -11, cross.dimer.outer = -13,
        repair.dimers = TRUE, repair.candidates = 500L, merge.delta = 0.5,
        off.target = -9, off.target.length = 3000L, repair.off.target = TRUE,
        off.target.candidates = 50L, weak = 0.25,
        lambda.set = 0.1, kappa = 0.25, gamma = 0.25)
    if (is.null(settings)) {
        return(options)
    }
    given <- conOptions(settings)
    for (name in names(design_setting_names)) {
        value <- given[[design_setting_names[[name]]]]
        if (length(value) == 1L && is.numeric(value) && !is.na(value)) {
            options[[name]] <- if (is.integer(options[[name]])) {
                as.integer(value)
            } else {
                as.numeric(value)
            }
        }
    }
    amplicon <- options$amplicon
    ends <- c(min = 1L, max = 2L)
    for (name in names(ends)) {
        key <- paste0("amplicon_", name)
        value <- given[[key]]
        if (length(value) == 1L && is.numeric(value) && !is.na(value)) {
            amplicon[ends[[name]]] <- if (is.finite(value)) {
                as.integer(value)
            } else {
                Inf
            }
        } else if (name == "max" && key %in% names(given) &&
                length(value) == 1L && is.na(value)) {
            # a longest amplicon that is set but empty: no upper limit
            amplicon[2] <- Inf
        }
    }
    options$amplicon <- amplicon
    options$gate <- gate_cutoff(settings)
    check_design_options(options)
}

# The free energy gate of the coverage (kcal/mol at 37 degrees Celsius) when
# a settings object does not name one.
default_gate <- -11

# The names of the design values among the options of the settings.
design_setting_names <- c(lambda = "lambda", beta = "beta",
    saturation = "saturation", mismatch.factor = "mismatch_factor",
    merge.delta = "merge_delta", local.iterations = "local_iterations",
    seed = "seed", cross.dimer = "cross_dimer_cutoff",
    cross.dimer.outer = "cross_dimer_outer_cutoff",
    off.target = "off_target_cutoff", weak = "weak_coverage",
    lambda.set = "set_lambda", kappa = "set_kappa", gamma = "set_gamma")

# the options of the settings that are no design values of their own
design_setting_extra <- c("amplicon_min", "amplicon_max")

#' The Free Energy Gate of the Coverage
#'
#' The cutoff in kcal/mol at 37 degrees Celsius that a binding event may have
#' at most to count as coverage: the maximum of the coverage constraint
#' \code{annealing_DeltaG}. Design and evaluation use the same value.
#'
#' @param settings A \code{DesignSettings} object.
#' @return The cutoff.
#' @keywords internal
gate_cutoff <- function(settings) {
    cvg <- cvg_constraints(settings)
    if ("annealing_DeltaG" %in% names(cvg)) {
        value <- as.numeric(cvg$annealing_DeltaG["max"])
        if (length(value) == 1L && !is.na(value)) {
            return(value)
        }
    }
    default_gate
}

# the allowed amplicon lengths as text; no longest amplicon is no upper limit
amplicon_text <- function(amplicon) {
    if (is.finite(amplicon[2])) {
        return(paste0(amplicon[1], " to ", amplicon[2], " bp"))
    }
    paste0("at least ", amplicon[1], " bp")
}

# stops with what is wrong with design values from settings
check_design_options <- function(options) {
    amplicon <- options$amplicon
    bad <- length(amplicon) != 2L || anyNA(amplicon)
    if (!bad) {
        bad <- amplicon[1] < 1L || amplicon[1] > amplicon[2]
    }
    if (bad) {
        stop("The amplicon length needs 'amplicon_min' of at least 1 and ",
            "not above 'amplicon_max' (now ", options$amplicon[1], " and ",
            options$amplicon[2], ").", call. = FALSE)
    }
    if (options$cross.dimer.outer > options$cross.dimer) {
        stop("'cross_dimer_outer_cutoff' (", options$cross.dimer.outer,
            ") must not be above 'cross_dimer_cutoff' (", options$cross.dimer,
            "): the outer cutoff is the one a swap may never introduce.",
            call. = FALSE)
    }
    if (options$local.iterations < 0L) {
        stop("'local_iterations' must not be negative.", call. = FALSE)
    }
    options
}

# the largest number of templates the design is tested and timed with
supported_templates <- 5000L

# the largest coverage of one direction in bytes, as DesignOptions::max_bytes
coverage_limit <- 2^31

# a design beyond the tested size runs, but says so
check_template_count <- function(n) {
    if (n > supported_templates) {
        warning("There are ", n, " templates: the design is tested up to ",
            supported_templates, " and may need much more time and memory.",
            call. = FALSE)
    }
    invisible()
}

# The coverage is one bit per candidate and template. Stops with what could be
# changed if that is more than the core holds.
check_coverage_size <- function(candidates, templates) {
    needed <- candidates * ceiling(templates / 64) * 8
    if (needed > coverage_limit) {
        stop("The design is too large: the coverage of ", candidates,
            " candidates on ", templates, " templates needs ",
            round(needed / 2^30, 1), " GiB of at most ",
            round(coverage_limit / 2^30, 1), ". Shorten the allowed binding ",
            "regions, narrow the primer lengths, lower 'max.degen' or split ",
            "the templates into groups.", call. = FALSE)
    }
    invisible(needed)
}

# One deadline for a whole design: returns a function that gives the seconds
# left before a step, and stops with an error naming the step if there are none.
design_deadline <- function(timeout) {
    started <- proc.time()[["elapsed"]]
    function(step) {
        left <- timeout - (proc.time()[["elapsed"]] - started)
        if (!is.finite(timeout)) {
            return(Inf)
        }
        if (left <= 0) {
            stop("The design did not finish within the timeout of ", timeout,
                " seconds (stopped before: ", step, ").", call. = FALSE)
        }
        left
    }
}

# the hard limits of the settings as the ranges of the store's properties
design_hard_limits <- function(settings) {
    limits <- constraintLimits(settings)
    own <- constraints(settings)
    pick <- function(name, from) {
        if (name %in% names(from)) from[[name]] else NULL
    }
    range <- function(setting) {
        c(if ("min" %in% names(setting)) setting[["min"]] else NA_real_,
            if ("max" %in% names(setting)) setting[["max"]] else NA_real_)
    }
    out <- list()
    length.setting <- pick("primer_length", own)
    if (!is.null(length.setting)) {
        out$length <- range(length.setting)
    }
    names.of <- c(gc_clamp = "gc_clamp", gc_ratio = "gc_ratio",
        no_runs = "runs", no_repeats = "repeats",
        self_dimerization = "self_dimer", secondary_structure = "hairpin")
    for (name in names(names.of)) {
        setting <- pick(name, limits)
        if (!is.null(setting)) {
            out[[names.of[[name]]]] <- range(setting)
        }
    }
    melting <- pick("melting_temp_range", limits)
    if (!is.null(melting)) {
        both <- range(melting)
        out$melting_lowest <- c(both[[1]], NA_real_)
        out$melting_highest <- c(NA_real_, both[[2]])
    }
    out
}

# The allowed region of each template, 1-based. In an anchored region only a
# site at the anchor counts, as in the evaluation (shifted_sites): the region
# is the anchor base itself, and a site that touches it is a site ("any").
anchor_bounds <- function(template.df, direction) {
    start <- as.integer(template.df[[paste0("Allowed_Start_", direction)]])
    end <- as.integer(template.df[[paste0("Allowed_End_", direction)]])
    anchored <- anchored_templates(template.df, direction)
    if (direction == "fw") {
        end[anchored] <- start[anchored]
    } else {
        start[anchored] <- end[anchored]
    }
    list(start = start, end = end)
}

# the region rule of one direction: an anchored region needs "any"
design_region_rule <- function(template.df, direction, rule) {
    if (any(anchored_templates(template.df, direction))) "any" else rule
}

# templates as the core reads them for one direction: the allowed regions
# counted on the strand that is searched
design_regions <- function(template.df, direction) {
    sequences <- core_sequences(
        stats::setNames(as.character(template.df$Sequence), template.df$ID),
        "template")
    width <- nchar(sequences)
    bounds <- anchor_bounds(template.df, direction)
    begin <- bounds$start - 1L
    end <- bounds$end
    if (direction == "rev") {
        mirrored <- width - end
        end <- width - begin
        begin <- mirrored
    }
    list(sequences = sequences, begin = begin, end = end)
}

#' Preparation of One Direction
#'
#' Rejects candidates beyond the hard limits and scores the rest.
#'
#' @param template.df Templates with their allowed regions.
#' @param direction \code{fw} or \code{rev}.
#' @param candidates A \code{Primers} object of candidates.
#' @param settings A \code{DesignSettings} object.
#' @param timeout Seconds.
#' @param options The defaults of \code{\link{design_options}}.
#'
#' @return A list with the allowed candidates and what the core needs.
#' @keywords internal
design_prepare <- function(template.df, direction, candidates, settings,
    timeout = Inf, options = design_options()) {
    column <- if (direction == "fw") "Forward" else "Reverse"
    sequences <- as.character(candidates[[column]])
    sequences[is.na(sequences)] <- ""
    pcr <- PCR(settings)
    # hard limits, the cheap ones first; the rest of the rows is not computed
    store <- session_store()
    rows <- rcpp_store_add(store$pointer, sequences)
    gated <- store_tiered(store, design_hard_limits(settings), pcr, 37, rows,
        timeout)
    allowed <- sequences != "" & is.na(gated$failed)
    prep <- list(direction = direction, candidates = candidates,
        sequences = sequences, allowed = which(allowed),
        n.candidates = nrow(candidates), settings = settings,
        failed = gated$failed,
        # the coverage of the allowed candidates, found by the first run
        cache = new.env(parent = emptyenv()),
        rejected = table(gated$failed[sequences != "" & !is.na(gated$failed)]))
    if (!any(allowed)) {
        return(prep)
    }
    kept <- sequences[allowed]
    deviations <- primer_deviations(kept, settings)
    prep$cost <- options$lambda * penalty_from_deviations(deviations,
        options$alpha)
    prep$melting <- data.frame(
        lowest = primer_property(kept, "melting_lowest", pcr),
        highest = primer_property(kept, "melting_highest", pcr))
    prep$templates <- design_regions(template.df, direction)
    other <- conOptions(settings)
    prep$mismatches <- other$allowed_mismatches
    prep$region <- design_region_rule(template.df, direction,
        other$allowed_region_definition)
    prep$coding <- NULL
    if (prep$mismatches > 0) {
        prep$coding <- template_coding(template.df, direction)
    }
    prep
}

# The windows of melting temperature [from, from + diff] that a set may use,
# or NULL if the settings do not limit the spread.
design_windows <- function(preps, settings, step = 1) {
    spread <- opti(settings)$melting_temp_diff
    if (is.null(spread) || !"max" %in% names(spread)) {
        return(NULL)
    }
    diff <- unname(spread["max"])
    lows <- unlist(lapply(preps, function(p) p$melting$lowest))
    low <- min(lows, na.rm = TRUE)
    high <- max(unlist(lapply(preps, function(p) p$melting$highest)),
        na.rm = TRUE)
    if (!is.finite(low) || !is.finite(high) || high - low <= diff) {
        return(NULL)
    }
    from <- seq(floor(low), high - diff, by = step)
    data.frame(from = from, to = from + diff)
}

# The coverage of the allowed candidates of one direction in the core, found on
# the first call and kept for the later ones.
design_coverage <- function(prep, timeout, options) {
    if (is.null(prep$cache$coverage)) {
        check_coverage_size(length(prep$allowed),
            length(prep$templates$sequences))
        prep$cache$coverage <- rcpp_design_coverage(
            prep$sequences[prep$allowed], prep$templates$sequences,
            prep$templates$begin, prep$templates$end, prep$direction == "rev",
            prep$region, as.integer(prep$mismatches), 1, options$gate,
            pcr_concentrations(PCR(prep$settings)), options$saturation,
            options$mismatch.factor, as.integer(prep$coding$state),
            as.integer(prep$coding$begin), as.integer(prep$coding$phase),
            core_threads(), timeout)
    }
    prep$cache$coverage
}

# The factors of a candidate table have a level for every candidate. A set
# keeps only its own: the others are carried into the result, and combining
# such columns takes seconds with many candidates.
drop_candidate_levels <- function(set) {
    for (column in c("ID", "Identifier")) {
        if (is.factor(set[[column]])) {
            set[[column]] <- droplevels(set[[column]])
        }
    }
    set
}

# frees the memory of the coverage of the preparations
design_release <- function(preps) {
    for (prep in preps) {
        if (!is.null(prep$cache$coverage)) {
            rcpp_design_release(prep$cache$coverage)
            prep$cache$coverage <- NULL
        }
    }
    invisible()
}

#' Runs of the Core for One Direction
#'
#' @param prep The result of \code{design_prepare}.
#' @param windows \code{NULL}, or a data frame of melting windows, one run each.
#' @param universe \code{NULL}, or a logical vector of the templates that count.
#' @param local.iterations Iterations of the local search.
#' @param prior The number of primers already chosen for the other direction.
#' @return A list of results of the core, one per window.
#' @keywords internal
design_run <- function(prep, required.cvg, max.primers, timeout, options,
    windows = NULL, universe = NULL,
    local.iterations = options$local.iterations, prior = 0L) {
    targets <- list()
    if (!is.null(windows)) {
        for (i in seq_len(nrow(windows))) {
            targets[[i]] <- prep$melting$lowest >= windows$from[i] &
                prep$melting$highest <= windows$to[i]
            targets[[i]][is.na(targets[[i]])] <- FALSE
        }
    }
    started <- proc.time()[["elapsed"]]
    coverage <- design_coverage(prep, timeout, options)
    left <- max(0, timeout - (proc.time()[["elapsed"]] - started))
    select <- function(beta) {
        rcpp_design_select(coverage, prep$cost, beta, required.cvg,
            max.primers, local.iterations, options$seed, options$exact.limit,
            targets, if (is.null(universe)) logical(0) else universe,
            !is.null(windows), core_threads(), left)
    }
    first <- select(options$beta)
    design_reweigh(first, select, options, required.cvg, prior)
}

# The weight of the binding quality (beta) when a set is large. A set that is
# expected to have fewer primers than `weight.from` is designed as it is. From
# there the weight falls linearly to zero at `weight.to` primers, where only
# coverage counts: a large set is the risk, and a strong binding quality costs
# coverage (ticket E9-31). The expected size is that of the first selection plus
# the primers `prior` of the other direction. The selection is repeated with the
# lower weight and the better result is kept: more templates up to the target,
# then fewer primers, then the first.
design_beta <- function(size, options) {
    span <- max(1, options$weight.to - options$weight.from)
    share <- min(1, max(0, (size - options$weight.from) / span))
    options$beta * (1 - share)
}

design_reweigh <- function(first, select, options, required.cvg, prior) {
    size <- prior + vapply(first, function(r) length(r$set), numeric(1))
    beta <- vapply(size, design_beta, numeric(1), options = options)
    for (i in seq_along(first)) {
        first[[i]]$beta <- options$beta
        first[[i]]$first_size <- length(first[[i]]$set)
        first[[i]]$first_covered <- sum(first[[i]]$covered)
    }
    if (all(beta >= options$beta)) {
        return(first)
    }
    # one repeat for all targets at the lowest weight needed
    second <- select(min(beta))
    for (i in seq_along(first)) {
        if (beta[i] >= options$beta) {
            next
        }
        a <- first[[i]]
        b <- second[[i]]
        wanted <- ceiling(required.cvg * a$coverable)
        got <- function(r) min(sum(r$covered), wanted)
        better <- got(b) > got(a) ||
            (got(b) == got(a) && length(b$set) < length(a$set))
        if (better) {
            b$beta <- min(beta)
            b$first_size <- a$first_size
            b$first_covered <- a$first_covered
            first[[i]] <- b
        }
    }
    first
}

# the window whose sets cover most templates, then use fewest primers, then
# cost least
design_best_window <- function(explored, n) {
    score <- vapply(seq_len(n), function(i) {
        covered <- Reduce(`&`, lapply(explored, function(e) e[[i]]$covered))
        sizes <- vapply(explored, function(e) length(e[[i]]$set), numeric(1))
        costs <- vapply(explored, function(e) e[[i]]$cost, numeric(1))
        size <- sum(sizes)
        cost <- sum(costs)
        c(sum(covered), size, cost)
    }, numeric(3))
    best <- 1
    for (i in seq_len(n)[-1]) {
        a <- score[, i]
        b <- score[, best]
        same <- a[1] == b[1]
        smaller <- a[2] < b[2]
        cheaper <- a[2] == b[2] && a[3] < b[3] - 1e-12
        better <- a[1] > b[1] || (same && (smaller || cheaper))
        if (better) {
            best <- i
        }
    }
    best
}

# Which templates can give an amplicon of an allowed length at all, from their
# binding regions: the longest amplicon runs from the first base of the forward
# region to the last base of the reverse region, the shortest from the latest
# forward site to the earliest reverse site (the anchor itself in an anchored
# region). The limits are hard: a template that cannot reach them is not
# designed for.
amplicon_reach <- function(template.df, amplicon, shortest_primer) {
    size <- nchar(template.df$Sequence)
    first <- function(x, default) ifelse(is.na(x), default, x)
    fw_first <- first(template.df$Allowed_Start_fw, 1L)
    fw_last <- first(template.df$Allowed_End_fw, size)
    rev_first <- first(template.df$Allowed_Start_rev, 1L)
    rev_last <- first(template.df$Allowed_End_rev, size)
    fw_late <- ifelse(anchored_templates(template.df, "fw"), fw_first,
        fw_last - shortest_primer + 1L)
    rev_early <- ifelse(anchored_templates(template.df, "rev"), rev_last,
        rev_first + shortest_primer - 1L)
    longest <- rev_last - fw_first + 1L
    shortest <- rev_early - fw_late + 1L
    data.frame(template = template.df$ID, shortest = shortest,
        longest = longest,
        reachable = longest >= amplicon[1] & shortest <= amplicon[2],
        stringsAsFactors = FALSE)
}

# Which templates have a forward and a reverse binding site that give an
# amplicon within the allowed lengths. Returns a data frame with one row per
# template: covered by a forward primer, by a reverse primer, and whether some
# pair of sites gives an allowed length.
amplicon_report <- function(opti, template.df, settings, range) {
    events <- find_binding_events(opti, template.df, settings)
    binds <- events[events$status == "binds", , drop = FALSE]
    ids <- as.character(template.df$ID)
    starts <- split(binds$start[binds$direction == "fw"],
        factor(binds$template[binds$direction == "fw"], ids))
    ends <- split(binds$end[binds$direction == "rev"],
        factor(binds$template[binds$direction == "rev"], ids))
    fits <- function(s, e) {
        if (length(s) == 0 || length(e) == 0) {
            return(FALSE)
        }
        width <- outer(e, s, "-") + 1
        any(width >= range[1] & width <= range[2])
    }
    data.frame(template = ids,
        forward = lengths(starts) > 0, reverse = lengths(ends) > 0,
        amplicon_ok = mapply(fits, starts, ends), stringsAsFactors = FALSE)
}

# Templates that only one direction covers need no primers of that direction:
# design the forward primers again for the templates the reverse set covers.
# The new set is kept if it covers all of them with no more primers.
design_repair_pairs <- function(state, run_gated, windows) {
    fw_covered <- state$founds$fw$covered
    pair <- fw_covered & state$founds$rev$covered
    if (identical(pair, fw_covered) || !any(pair)) {
        return(state)
    }
    again <- run_gated(state$preps$fw, windows, pair)[[1]]
    smaller <- length(again$set) <= length(state$founds$fw$set)
    if (all(again$covered[pair]) && smaller) {
        state$founds$fw <- again
        state$universes$fw <- pair
        state$repaired <- TRUE
    }
    state
}

# The sequences of the set of one direction.
design_sequences <- function(state, direction) {
    prep <- state$preps[[direction]]
    prep$sequences[prep$allowed[state$founds[[direction]]$set]]
}

# Free energies of all pairs of the sets.
design_dimer_pairs <- function(state, pcr) {
    directions <- names(state$founds)
    sequences <- lapply(directions, function(d) design_sequences(state, d))
    names(sequences) <- directions
    dimer_pairs(sequences, pcr)
}

# Free energies of all pairs of the sequences of a list by direction.
dimer_pairs <- function(sequences, pcr) {
    directions <- names(sequences)
    owner <- rep(directions, lengths(sequences))
    position <- sequence(lengths(sequences))
    sequences <- unlist(sequences)
    if (length(sequences) < 2) {
        none <- integer(0)
        empty <- character(0)
        columns <- list(a = none, b = none, energy = numeric(0), tier = empty,
            owner_a = empty, owner_b = empty, position_a = none,
            position_b = none)
        return(as.data.frame(columns))
    }
    index <- utils::combn(length(sequences), 2)
    energy <- native_dimer_data(sequences[index[1, ]], sequences[index[2, ]],
        pcr, no.structures = TRUE)$DeltaG
    data.frame(a = index[1, ], b = index[2, ], energy = energy,
        tier = paste(owner[index[1, ]], owner[index[2, ]], sep = "-"),
        owner_a = owner[index[1, ]], owner_b = owner[index[2, ]],
        position_a = position[index[1, ]], position_b = position[index[2, ]],
        stringsAsFactors = FALSE)
}

# The pairs of a set after one of its primers was dropped: no energy changes,
# only the numbers of the primers after it.
drop_dimer_pairs <- function(pairs, direction, position) {
    on.a <- pairs$owner_a == direction & pairs$position_a == position
    on.b <- pairs$owner_b == direction & pairs$position_b == position
    if (!any(on.a) && !any(on.b)) {
        return(pairs)
    }
    index <- if (any(on.a)) pairs$a[which(on.a)[1]] else
        pairs$b[which(on.b)[1]]
    pairs <- pairs[!(on.a | on.b), , drop = FALSE]
    for (side in c("a", "b")) {
        owner <- pairs[[paste0("owner_", side)]]
        name <- paste0("position_", side)
        later <- owner == direction & pairs[[name]] > position
        pairs[[name]][later] <- pairs[[name]][later] - 1L
        later <- pairs[[side]] > index
        pairs[[side]][later] <- pairs[[side]][later] - 1L
    }
    rownames(pairs) <- NULL
    pairs
}

# the candidates of a direction within the chosen melting window
design_in_window <- function(prep, window) {
    if (is.null(window)) {
        return(rep(TRUE, length(prep$allowed)))
    }
    inside <- prep$melting$lowest >= window$from[1] &
        prep$melting$highest <= window$to[1]
    inside %in% TRUE
}

# The cross dimers that candidates would form in the place of one primer: the
# rows of `pairs` of that primer, the new energies (one column per candidate),
# and the numbers of pairs below both cutoffs for the primer and for each
# candidate.
swap_dimers <- function(state, direction, position, pairs, batch, pcr,
    options) {
    prep <- state$preps[[direction]]
    on.a <- pairs$owner_a == direction & pairs$position_a == position
    on.b <- pairs$owner_b == direction & pairs$position_b == position
    mine <- which(on.a | on.b)
    if (length(mine) == 0) {
        none <- integer(length(batch))
        return(list(pairs = mine, energy = matrix(numeric(0), 0, length(batch)),
                before = 0, before.outer = 0, now = none, far = none))
    }
    # on which side of each of these pairs it stands
    first <- on.a[mine]
    sequences <- unlist(lapply(names(state$founds), function(d) {
        design_sequences(state, d)
    }))
    rest <- sequences[ifelse(first, pairs$b[mine], pairs$a[mine])]
    new <- rep(prep$sequences[prep$allowed[batch]], each = length(mine))
    other <- rep(rest, times = length(batch))
    left.side <- rep(first, times = length(batch))
    energy <- native_dimer_data(ifelse(left.side, new, other),
        ifelse(left.side, other, new), pcr, no.structures = TRUE)$DeltaG
    count <- function(values, limit) {
        colSums(matrix(!is.na(values) & values < limit, length(mine)))
    }
    list(pairs = mine, energy = matrix(energy, length(mine)),
        before = count(pairs$energy[mine], options$cross.dimer),
        before.outer = count(pairs$energy[mine], options$cross.dimer.outer),
        now = count(energy, options$cross.dimer),
        far = count(energy, options$cross.dimer.outer))
}

# A replacement for one primer of the set that forms fewer bad pairs: it covers
# what only that primer covered, and forms no more pairs beyond the outer cutoff
# than that primer did. Of the first batch that holds one, that with the fewest
# bad pairs is taken, then the cheapest, then the one that binds best. Returns
# NULL if there is none, and else the new set of the direction and, unless the
# primer was dropped, the new energies of its pairs.
design_swap <- function(state, direction, position, pairs, window, options,
    pcr, timeout) {
    prep <- state$preps[[direction]]
    set <- state$founds[[direction]]$set
    coverage <- design_coverage(prep, timeout, options)
    found <- rcpp_design_replacements(coverage, set, position, prep$cost,
        design_in_window(prep, window), options$repair.candidates)
    if (!found$needed) {
        return(list(set = set[-position], energy = NULL))
    }
    batches <- split(found$candidates,
        ceiling(seq_along(found$candidates) / 50))
    for (batch in batches) {
        dimers <- swap_dimers(state, direction, position, pairs, batch, pcr,
            options)
        ok <- which(dimers$now < dimers$before &
                dimers$far <= dimers$before.outer)
        if (length(ok) == 0) {
            next
        }
        ok <- ok[dimers$now[ok] == min(dimers$now[ok])]
        ok <- ok[prep$cost[batch[ok]] == min(prep$cost[batch[ok]])]
        if (length(ok) > 1) {
            quality <- rcpp_design_replacement_quality(coverage, set,
                position, batch[ok], core_threads(), timeout)
            ok <- ok[which.max(quality)]
        }
        set[position] <- batch[ok]
        return(list(set = set, energy = dimers$energy[, ok],
                pairs = dimers$pairs))
    }
    NULL
}

# the coverage, bound and subsets of the sets that changed after the selection
design_reassess <- function(state, changed, window, options, left) {
    for (direction in changed) {
        prep <- state$preps[[direction]]
        timeout <- left("repair")
        new <- rcpp_design_assess(design_coverage(prep, timeout, options),
            state$founds[[direction]]$set, prep$cost,
            design_in_window(prep, window), options$exact.limit,
            core_threads(), timeout)
        fields <- c("covered", "cost", "lower_bound", "subset_size",
            "subset_covered", "subset_exact", "subset_members")
        state$founds[[direction]][fields] <- new[fields]
    }
    state
}

# Late repair of cross dimers (E7-05, E8-01): replace single primers of bad
# pairs. Every swap lowers the number of bad pairs, so there are no more swaps
# than bad pairs at the start, and every primer is tried once. `left` gives the
# time that remains.
design_repair_dimers <- function(state, window, options, pcr, left) {
    cutoff <- options$cross.dimer
    started <- proc.time()[["elapsed"]]
    pairs <- design_dimer_pairs(state, pcr)
    bad_pairs <- function() {
        bad <- pairs[!is.na(pairs$energy) & pairs$energy < cutoff, ,
            drop = FALSE]
        bad[order(bad$energy), , drop = FALSE]
    }
    bad <- bad_pairs()
    first <- nrow(bad)
    attempts <- list()
    tried <- character(0)
    changed <- character(0)
    swaps <- 0L
    i <- 1L
    while (options$repair.dimers && i <= nrow(bad)) {
        improved <- FALSE
        for (side in c("a", "b")) {
            direction <- bad[[paste0("owner_", side)]][i]
            position <- bad[[paste0("position_", side)]][i]
            id <- paste(direction, state$founds[[direction]]$set[position])
            if (id %in% tried) {
                next
            }
            tried <- c(tried, id)
            swap <- design_swap(state, direction, position, pairs, window,
                options, pcr, left("cross dimers"))
            attempts[[length(attempts) + 1]] <- data.frame(
                round = swaps + 1L, tier = bad$tier[i],
                accepted = !is.null(swap), stringsAsFactors = FALSE)
            if (is.null(swap)) {
                next
            }
            state$founds[[direction]]$set <- swap$set
            if (is.null(swap$energy)) {
                pairs <- drop_dimer_pairs(pairs, direction, position)
            } else {
                pairs$energy[swap$pairs] <- swap$energy
            }
            changed <- union(changed, direction)
            swaps <- swaps + 1L
            improved <- TRUE
            break
        }
        if (improved) {
            bad <- bad_pairs()
            i <- 1L
        } else {
            i <- i + 1L
        }
    }
    state <- design_reassess(state, changed, window, options, left)
    # for the off-target step that follows
    state$pairs <- pairs
    attempts <- if (length(attempts) > 0) do.call(rbind, attempts) else
        data.frame(round = integer(0), tier = character(0),
            accepted = logical(0))
    reason <- if (options$repair.dimers) {
        "no replacement keeps the coverage"
    } else {
        "repair switched off"
    }
    state$dimers <- list(cutoff = cutoff, outer = options$cross.dimer.outer,
        before = first, after = nrow(bad), swaps = swaps,
        attempts = attempts, remaining = if (nrow(bad) > 0)
            cbind(bad, reason = reason) else bad,
        seconds = proc.time()[["elapsed"]] - started)
    state
}

# IUPAC code of the union of the bases of two positions, and the number of
# bases a code stands for.
iupac_sets <- c(A = "A", C = "C", G = "G", T = "T", R = "AG", Y = "CT",
    S = "CG", W = "AT", K = "GT", M = "AC", B = "CGT", D = "AGT", H = "ACT",
    V = "ACG", N = "ACGT")

merge_sequences <- function(first, second) {
    one <- strsplit(toupper(first), "")[[1]]
    two <- strsplit(toupper(second), "")[[1]]
    bases <- function(code) strsplit(iupac_sets[[code]], "")[[1]]
    join <- function(x, y) {
        both <- paste(sort(unique(c(bases(x), bases(y)))), collapse = "")
        names(iupac_sets)[match(both, iupac_sets)]
    }
    union <- mapply(join, one, two, USE.NAMES = FALSE)
    paste(union, collapse = "")
}

# The pairs of sequences (columns of indices) that could merge into at most
# `max.degen` variants: of equal length, and different at so few positions that
# the variants can be that few (each such position at least doubles them).
merge_candidates <- function(sequences, max.degen) {
    none <- matrix(integer(0), 2, 0)
    if (length(sequences) < 2 || max.degen < 2) {
        return(none)
    }
    positions <- floor(log2(max.degen) + 1e-9)
    by.length <- split(seq_along(sequences), nchar(sequences))
    found <- lapply(by.length, function(members) {
        if (length(members) < 2) {
            return(none)
        }
        bases <- vapply(strsplit(toupper(sequences[members]), ""),
            identity, character(nchar(sequences[members[1]])))
        pairs <- lapply(seq_len(length(members) - 1), function(i) {
            later <- (i + 1):length(members)
            differ <- colSums(bases[, later, drop = FALSE] != bases[, i])
            near <- later[differ <= positions]
            rbind(rep(members[i], length(near)), members[near])
        })
        do.call(cbind, pairs)
    })
    pairs <- do.call(cbind, c(list(none), unname(found)))
    # in the order of all pairs, which decides between equal merges
    pairs[, order(pairs[1, ], pairs[2, ]), drop = FALSE]
}

sequence_degeneracy <- function(sequence) {
    letters <- strsplit(toupper(sequence), "")[[1]]
    prod(nchar(iupac_sets[letters]))
}

# Which templates each sequence covers, judged as the design judges it.
sequence_coverage <- function(sequences, template.df, settings, direction,
    ids = paste0("s", seq_along(sequences))) {
    empty <- rep("", length(sequences))
    primers <- data.frame(ID = ids,
        Forward = if (direction == "fw") sequences else empty,
        Reverse = if (direction == "rev") sequences else empty,
        stringsAsFactors = FALSE)
    events <- find_binding_events(primers, template.df, settings)
    covering_matrix(events, primers, template.df)
}

# Degenerate consolidation (E7-08): primers of one direction that differ at a
# few positions are replaced by their degenerate merge if the merge is within
# `max.degen` variants, covers every template that either covered, and its
# penalty (worst variant, diluted) is at most the worst of both plus
# `options$merge.delta`, and it forms no more pairs below `options$cross.dimer`
# with the other primers of the set (`others` are those of the other direction)
# than its sources did. Repeats until no pair can be merged.
design_consolidate <- function(set, direction, template.df, settings,
    max.degen, options, others = character(0)) {
    column <- if (direction == "fw") "Forward" else "Reverse"
    sequences <- as.character(set[[column]])
    merges <- list()
    penalty <- function(x) {
        penalty_from_deviations(primer_deviations(x, settings), options$alpha)
    }
    pcr <- PCR(settings)
    bad_pairs <- function(x, rest) {
        if (length(rest) == 0) {
            return(0L)
        }
        energy <- native_dimer_data(rep(x, each = length(rest)),
            rep(rest, times = length(x)), pcr, no.structures = TRUE)$DeltaG
        sum(energy < options$cross.dimer, na.rm = TRUE)
    }
    repeat {
        pairs <- merge_candidates(sequences, max.degen)
        merged <- character(ncol(pairs))
        degeneracy <- numeric(ncol(pairs))
        for (k in seq_len(ncol(pairs))) {
            merged[k] <- merge_sequences(sequences[pairs[1, k]],
                sequences[pairs[2, k]])
            degeneracy[k] <- sequence_degeneracy(merged[k])
        }
        likely <- which(degeneracy <= max.degen)
        likely <- likely[order(degeneracy[likely], likely)]
        done <- FALSE
        for (k in likely) {
            i <- pairs[1, k]
            j <- pairs[2, k]
            both <- c(sequences[i], sequences[j], merged[k])
            cover <- sequence_coverage(both, template.df, settings, direction)
            kept <- all(cover[3, ][cover[1, ] | cover[2, ]])
            costs <- penalty(both)
            allowed <- costs[3] <= max(costs[1:2]) + options$merge.delta
            rest <- c(sequences[-c(i, j)], others)
            quiet <- !kept || !allowed ||
                bad_pairs(both[3], rest) <= bad_pairs(both[1:2], rest)
            if (kept && allowed && quiet) {
                merges[[length(merges) + 1]] <- data.frame(first = both[1],
                    second = both[2], merged = both[3],
                    degeneracy = degeneracy[k], stringsAsFactors = FALSE)
                sequences[i] <- merged[k]
                sequences <- sequences[-j]
                set <- set[-j, ]
                set[[column]][i] <- merged[k]
                done <- TRUE
                break
            }
        }
        if (!done) {
            break
        }
    }
    list(set = set, merges = if (length(merges) > 0) do.call(rbind, merges))
}

# Off-target binding of the final set: sites outside the allowed region that
# bind at the cutoff, per primer, and the number of likely products.
off_target_report <- function(opti, template.df, settings, cutoff,
    max.length = 3000) {
    rules <- coverage_rules(settings)
    found <- core_off_targets(opti, template.df, rules$allowed.mismatches,
        rules$region, max.product.length = max.length,
        max.free.energy = cutoff, pcr = PCR(settings))
    sites <- found$sites
    off <- sites[!sites$on_target & sites$binds, , drop = FALSE]
    ids <- as.character(opti$ID)
    count <- tabulate(off$primer, nbins = length(ids))
    strongest <- rep(NA_real_, length(ids))
    affected <- integer(length(ids))
    for (i in unique(off$primer)) {
        rows <- off[off$primer == i, , drop = FALSE]
        strongest[i] <- suppressWarnings(min(rows$free_energy, na.rm = TRUE))
        affected[i] <- length(unique(rows$template))
    }
    strongest[is.infinite(strongest)] <- NA_real_
    # of these, what can give an unintended product
    single <- length(unique(sites$direction)) == 1
    counted <- off_target_by_primer(off_target_rows(off_target_table(sites),
            single, max.length), nrow(template.df), cutoff)
    column <- function(name, empty) {
        values <- rep(empty, length(ids))
        values[counted$slot] <- counted[[name]]
        values
    }
    list(cutoff = cutoff, sites = nrow(off), products = found$product_count,
        primers = data.frame(primer = ids, sites = count,
            strongest = strongest, templates = affected,
            product.templates = column("templates", 0L),
            product.strongest = column("strongest", NA_real_),
            penalty = column("penalty", 0), stringsAsFactors = FALSE))
}

# Binding of the covering events of a set: quality of the best event of every
# covered template, the share of perfect matches, the median free energy, and
# the templates that are covered only weakly.
binding_summary <- function(opti, template.df, settings, options) {
    events <- find_binding_events(opti, template.df, settings)
    binds <- events[events$status == "binds", , drop = FALSE]
    quality <- binding_quality(binds$free_energy, binds$mismatches,
        options$gate, options$saturation, options$mismatch.factor)
    best <- tapply(quality, binds$template, max)
    # a template counts as covered if the set amplifies it: in both
    # directions, with an amplicon of an allowed length
    cover <- covering_matrix(events, opti, template.df, options$amplicon)
    covered <- colSums(attr(cover, "amplifying")) > 0
    names(covered) <- template.df$ID
    per_template <- rep(NA_real_, length(covered))
    per_template[match(names(best), names(covered))] <- as.numeric(best)
    per_template[!covered] <- NA_real_
    list(covered = covered, quality = per_template,
        mean_quality = if (any(covered)) mean(per_template[covered],
            na.rm = TRUE) else NA_real_,
        perfect = mean(binds$mismatches == 0),
        median_energy = stats::median(binds$free_energy, na.rm = TRUE),
        saturated = mean(quality >= 1),
        weak = sum(covered & per_template < options$weak, na.rm = TRUE))
}

# The score of the final set with its components (E7-09, roadmap section 4.2).
design_score <- function(opti, template.df, settings, options, binding,
    reports, dimers, off_target) {
    sequences <- c(as.character(opti$Forward), as.character(opti$Reverse))
    deviations <- primer_deviations(sequences[sequences != ""], settings)
    penalties <- penalty_from_deviations(deviations, options$alpha)
    extra <- c(spread = 0, dimer = 0, off_target = 0)
    spread <- opti(settings)$melting_temp_diff
    low <- suppressWarnings(min(opti$melting_lowest, na.rm = TRUE))
    high <- suppressWarnings(max(opti$melting_highest, na.rm = TRUE))
    if (!is.null(spread) && is.finite(low) && is.finite(high)) {
        extra[["spread"]] <- max(0, high - low - unname(spread["max"])) / 5
    }
    worst <- suppressWarnings(min(dimers$energy, na.rm = TRUE))
    if (is.finite(worst)) {
        extra[["dimer"]] <- max(0, options$cross.dimer - worst) / 2
    }
    off <- off_target$primers$penalty
    extra[["off_target"]] <- if (length(off) > 0) max(off) else 0
    bound <- vapply(reports[intersect(names(reports), c("fw", "rev"))],
        function(r) r$lower_bound, numeric(1))
    # without reports (a given set) the lower bound of the size is not known
    n.lb <- if (length(bound) == 0L) NA_real_ else sum(bound)
    scored <- score_primer_set(mean(binding$covered), penalties,
        binding$mean_quality, n.lb, extra, options$alpha,
        options$lambda.set, options$kappa, options$gamma)
    scored$primer_penalties <- penalties
    scored$extra <- extra
    scored
}

# The score of a given set of primers (E9-19): the components of the score of
# a design, with what a set shows by itself. The size term needs the lower bound
# of a design and stays out.
set_score <- function(primer.df, template.df, settings,
    options = design_options(settings)) {
    gate <- function(code) with_gate(options$gate, settings, code)
    binding <- gate(binding_summary(primer.df, template.df, settings, options))
    cutoff <- options$off.target
    longest <- options$off.target.length
    report <- function() {
        off_target_report(primer.df, template.df, settings, cutoff, longest)
    }
    off_target <- gate(report())
    ordered <- list()
    if (any(primer.df$Forward != "")) {
        ordered$fw <- as.character(primer.df$Forward[primer.df$Forward != ""])
    }
    if (any(primer.df$Reverse != "")) {
        ordered$rev <- as.character(primer.df$Reverse[primer.df$Reverse != ""])
    }
    dimers <- dimer_pairs(ordered, PCR(settings))
    design_score(primer.df, template.df, settings, options, binding,
        list(), dimers, off_target)
}

# Reports a step to the progress function of the caller, if there is one.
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
            as.integer(prep$mismatches), prep$region, coding = coding,
            gate = gate)$sites
    }
    concentrations <- pcr_concentrations(PCR(prep$settings))
    on <- list(cutoff = options$gate, concentrations = concentrations)
    gated <- sites(on)
    free <- sites(list(cutoff = NA_real_, concentrations = numeric(7)))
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
            advice[k] <- paste("allow more mismatches or widen the binding",
                "region")
        }
    }
    data.frame(template = as.character(template.df$ID[uncovered]),
        reason = reason, detail = detail, advice = advice,
        stringsAsFactors = FALSE)
}

#' Summary of a Design
#'
#' Writes what a design says about itself: the score with its components, for
#' each direction the number of primers against the greedy size and the lower
#' bound, the coverage by set size, the templates that stay uncovered and why,
#' melting window, merges, amplicons, cross dimers, off-target sites and
#' binding strength.
#'
#' @param result The result of \code{\link{design_primers}}.
#' @param quiet Whether the text is only returned.
#' @return The lines of text, invisibly if printed.
#' @export
#' @examples
#' data(Ippolito)
#' result <- design_primers(template.df[1:20, ], "fw", settings)
#' design_summary(result)
design_summary <- function(result, quiet = FALSE) {
    report <- result$report
    out <- new.env()
    out$lines <- character(0)
    add <- function(...) {
        out$lines <- c(out$lines, paste0(...))
    }
    if (!is.null(result$score)) {
        score <- result$score
        lost <- paste(names(score$lost), "=", round(score$lost, 1),
            collapse = ", ")
        add("Score ", round(score$score, 1), " of 100, relative to the ",
            "settings used (points lost: ", lost, ")")
    }
    for (direction in intersect(c("fw", "rev"), names(report))) {
        one <- report[[direction]]
        add(if (direction == "fw") "Forward" else "Reverse", " primers: ",
            one$size, " (greedy ", one$greedy_size, ", at least ",
            one$lower_bound, " needed); ", one$coverable, " templates can ",
            "be covered, ", length(one$uncovered), " are not.")
        if (!is.null(one$window)) {
            add("  Melting temperatures within ", one$window$from, " to ",
                one$window$to, " C")
        }
        sub <- one$subsets
        if (nrow(sub) > 0) {
            marks <- ifelse(sub$exact, "", "*")
            sizes <- paste0(sub$size, ": ", sub$covered, marks, collapse = ", ")
            note <- if (all(sub$exact)) "" else "  (* best found, not proven)"
            add("  Covered by the best subsets: ", sizes, note)
        }
        if (!is.null(one$explanation)) {
            reasons <- table(one$explanation$reason)
            named <- paste(names(reasons), reasons, sep = " = ")
            add("  Uncovered templates: ", paste(named, collapse = ", "))
            advice <- unique(one$explanation$advice)
            add("  What could be changed: ", paste(advice, collapse = "; "))
        }
        if (!is.null(one$merged)) {
            add("  Merged into degenerate primers: ", nrow(one$merged))
        }
    }
    if (!is.null(report$pairs)) {
        both <- report$pairs$forward & report$pairs$reverse
        add("Pairs: ", sum(both), " templates covered by both directions, ",
            sum(both & report$pairs$amplicon_ok), " with an allowed amplicon")
    }
    if (!is.null(report$dimers)) {
        add("Cross dimers below ", report$dimers$cutoff, " kcal/mol: ",
            report$dimers$before, " before repair, ", report$dimers$final,
            " in the final set (", report$dimers$swaps, " swaps)")
    }
    if (!is.null(report$off_target)) {
        add("Off-target sites that bind at ", report$off_target$cutoff,
            " kcal/mol: ", report$off_target$sites, "; likely products: ",
            report$off_target$products)
        repair <- report$off_target$repair
        if (!is.null(repair) && repair$flagged.before > 0) {
            add("Primers that can give unintended products: ",
                repair$flagged.after, " (", repair$flagged.before,
                " before ", repair$swaps, " swaps)")
        }
    }
    if (!is.null(report$binding)) {
        binding <- report$binding
        add("Binding: mean quality ", round(binding$mean_quality, 2),
            ", perfect matches ", round(100 * binding$perfect), "%, median ",
            round(binding$median_energy, 1), " kcal/mol, ", binding$weak,
            " templates covered only weakly")
    }
    if (!quiet) {
        writeLines(out$lines)
        return(invisible(out$lines))
    }
    out$lines
}

# what the design says about itself: sizes, bound, subsets and what is left
design_report <- function(prep, found, template.df, window = NULL) {
    report <- list(direction = prep$direction, candidates = prep$n.candidates,
        allowed = length(prep$allowed), rejected = prep$rejected,
        window = window)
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
    report$subsets <- data.frame(size = found$subset_size,
        covered = found$subset_covered, exact = found$subset_exact)
    report$subset_members <- found$subset_members
    report$local <- c(iterations = found$local_iterations,
        improvements = found$local_improvements, dropped = found$local_dropped,
        swaps = found$local_swaps)
    report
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
    progress = NULL) {
    left <- design_deadline(timeout)
    directions <- if (mode.directionality == "both") c("fw", "rev") else
        mode.directionality
    lengths <- filters(settings)$primer_length
    region <- conOptions(settings)$allowed_region_definition
    preps <- list()
    for (direction in directions) {
        candidates <- primer.df
        if (length(candidates) != 0) {
            column <- if (direction == "fw") "Forward" else "Reverse"
            candidates <- candidates[candidates[[column]] != "", ]
        } else {
            message("# Candidates for the ", direction, " primers")
            design_progress(progress, 0.1, paste("Candidates:", direction))
            left("candidates")
            candidates <- get_initial_primers(sample.name, template.df, lengths,
                direction, region, max.degen = max.degen,
                cluster.mismatches = cluster.mismatches)
        }
        preps[[direction]] <- design_prepare(template.df, direction,
            candidates, settings, left("limits of the candidates"), options)
        message("#  ", nrow(candidates), " candidates, ",
            length(preps[[direction]]$allowed), " within the limits, on ",
            nrow(template.df), " templates")
        # fail before the other direction is prepared
        check_coverage_size(length(preps[[direction]]$allowed),
            nrow(template.df))
    }
    usable <- vapply(preps, function(p) length(p$allowed) > 0, logical(1))
    if (!any(usable)) {
        rejected <- unlist(lapply(preps, function(p) {
            stats::setNames(as.integer(p$rejected), names(p$rejected))
        }))
        counts <- tapply(rejected, names(rejected), sum)
        why <- if (length(counts) > 0) paste0(" Candidates rejected by: ",
            paste(names(counts), counts, sep = " = ", collapse = ", "), ".")
        else ""
        warning("No primers could be designed with the current settings.",
            why, call. = FALSE)
        return(NULL)
    }
    # also on an error or an interrupt
    on.exit(design_release(preps), add = TRUE)
    gate <- function(code) with_gate(options$gate, settings, code)
    run_gated <- function(p, windows, universe,
        iterations = options$local.iterations, prior = 0L) {
        run <- function() {
            design_run(p, required.cvg, max.primers, left("selection"), options,
                windows, universe, iterations, prior)
        }
        gate(run())
    }
    # one melting window for the whole set; the best is the one that covers
    # most templates, with the fewest primers
    windows <- design_windows(preps[usable], settings)
    window <- NULL
    if (!is.null(windows)) {
        message("# Melting temperature windows: ", nrow(windows))
        design_progress(progress, 0.1, "Melting temperature windows")
        explore <- function(p) run_gated(p, windows, NULL, 0L)
        explored <- lapply(preps[usable], explore)
        best <- design_best_window(explored, nrow(windows))
        window <- windows[best, ]
        windows <- windows[best, , drop = FALSE]
    }
    state <- list(preps = list(), founds = list(), universes = list())
    universe <- NULL
    reach <- NULL
    if (mode.directionality == "both") {
        reach <- amplicon_reach(template.df, options$amplicon, lengths[1])
        if (!all(reach$reachable)) {
            universe <- reach$reachable
            message("#  ", sum(!reach$reachable), " templates cannot give an ",
                "amplicon of ", amplicon_text(options$amplicon),
                " and are not designed for.")
            bad <- utils::head(which(!reach$reachable), 3)
            shown <- paste0(reach$template[bad], " (", reach$shortest[bad],
                " to ", reach$longest[bad], " bp)", collapse = ", ")
            report_reach <- if (any(reach$reachable)) warning else stop
            report_reach(sum(!reach$reachable), " templates cannot give an ",
                "amplicon within the allowed lengths (",
                amplicon_text(options$amplicon), "), for example ", shown,
                ". Raise 'amplicon_max' in the settings ",
                "(a long PCR needs a suitable polymerase) or change the ",
                "binding regions. Templates out of reach stay uncovered.",
                call. = FALSE)
        }
    }
    for (direction in directions[usable]) {
        message("# Design of the ", direction, " primers")
        design_progress(progress, 0.2, paste("Design:", direction))
        prep <- preps[[direction]]
        prior <- length(state$founds[[setdiff(c("fw", "rev"), direction)]]$set)
        found <- run_gated(prep, windows, universe, prior = prior)[[1]]
        if (found$beta < options$beta) {
            message("#  A large set: coverage weighs more than binding ",
                "strength (beta ", signif(options$beta, 3), " to ",
                signif(found$beta, 3), "): ", length(found$set), " primers ",
                "covering ", sum(found$covered), " templates instead of ",
                found$first_size, " covering ", found$first_covered, ".")
        }
        state$preps[[direction]] <- prep
        state$founds[[direction]] <- found
        state$universes[direction] <- list(universe)
        if (mode.directionality == "both" && direction == "fw") {
            # the reverse primers serve the templates the forward ones cover
            universe <- found$covered
        }
        message("#  ", length(found$set), " primers cover ",
            sum(found$covered), " of ", nrow(template.df), " templates (",
            found$coverable, " are within reach of the candidates).")
    }
    if (all(c("fw", "rev") %in% names(state$founds))) {
        state <- design_repair_pairs(state, run_gated, windows)
    }
    design_progress(progress, 0.1, "Cross dimers")
    state <- design_repair_dimers(state, windows, options, PCR(settings),
        left)
    design_progress(progress, 0.05, "Off-target binding")
    state <- design_repair_off_target(state, template.df, settings, window,
        options, left)
    if (state$off.target$flagged.before > 0) {
        changes <- if (options$repair.off.target) {
            paste0(state$off.target$flagged.after, " after ",
                state$off.target$swaps, " swaps")
        } else {
            "not repaired"
        }
        message("#  Off-target: ", state$off.target$flagged.before,
            " primers can give unintended products, ", changes, ".")
    }
    # no more selections: free the coverage before the final checks
    design_release(preps)
    if (state$dimers$before > 0) {
        repaired <- if (options$repair.dimers) {
            paste0(state$dimers$after, " after ", state$dimers$swaps, " swaps")
        } else {
            "not repaired"
        }
        message("#  Cross dimers: ", state$dimers$before, " pairs below ",
            options$cross.dimer, " kcal/mol, ", repaired, ".")
    }
    chosen <- list()
    reports <- list()
    reports$amplicon_reach <- reach
    for (direction in names(state$founds)) {
        prep <- state$preps[[direction]]
        found <- state$founds[[direction]]
        reports[[direction]] <- design_report(prep, found, template.df,
            window)
        missing <- reports[[direction]]$uncovered
        explain <- function() {
            design_explain(prep, missing, template.df, options)
        }
        reports[[direction]]$explanation <- gate(explain())
        chosen[[direction]] <- drop_candidate_levels(
            prep$candidates[prep$allowed[found$set], ])
        if (length(found$set) > options$warn.size) {
            warning("The ", direction, " set has ", length(found$set),
                " primers; sets of more than ", options$warn.size,
                " are hard to use in one multiplex reaction. Consider ",
                "splitting the templates into groups (for example by subtype ",
                "or gene family) and designing one primer set for each ",
                "reaction.", call. = FALSE)
        }
    }
    reports$dimers <- state$dimers
    for (direction in names(chosen)) {
        other <- setdiff(names(chosen), direction)
        beside <- character(0)
        if (length(other) == 1) {
            column <- if (other == "fw") "Forward" else "Reverse"
            beside <- as.character(chosen[[other]][[column]])
        }
        consolidate <- function() {
            design_consolidate(chosen[[direction]], direction, template.df,
                settings, max.degen, options, beside)
        }
        merging <- gate(consolidate())
        reports[[direction]]$merged <- merging$merges
        if (!is.null(merging$merges)) {
            message("#  ", nrow(merging$merges), " ", direction,
                " primers merged into degenerate primers.")
        }
        chosen[[direction]] <- merging$set
    }
    if (isTRUE(state$repaired)) {
        reports$fw$repaired <- TRUE
    }
    design_progress(progress, 0.1, "Final checks")
    left("final checks")
    opti <- Reduce(my_rbind, chosen)
    opti <- gate(check_constraints(opti, template.df, settings))
    off_target <- function() {
        off_target_report(opti, template.df, settings, options$off.target,
            options$off.target.length)
    }
    reports$off_target <- gate(off_target())
    reports$off_target$repair <- state$off.target
    if (reports$off_target$sites > 0) {
        message("#  Off-target sites that bind at ", options$off.target,
            " kcal/mol or stronger: ", reports$off_target$sites, ".")
    }
    ordered <- lapply(names(chosen), function(d) {
        as.character(chosen[[d]][[if (d == "fw") "Forward" else "Reverse"]])
    })
    names(ordered) <- names(chosen)
    final <- dimer_pairs(ordered, PCR(settings))
    reports$dimers$final <- sum(final$energy < options$cross.dimer,
        na.rm = TRUE)
    summary_of <- function() {
        binding_summary(opti, template.df, settings, options)
    }
    binding <- gate(summary_of())
    shown <- c("mean_quality", "perfect", "median_energy", "saturated", "weak")
    reports$binding <- binding[shown]
    if (binding$weak > 0) {
        message("#  ", binding$weak, " templates are covered only by weak ",
            "binding.")
    }
    scored <- design_score(opti, template.df, settings, options, binding,
        reports, final, reports$off_target)
    reports$score <- scored
    pairs <- NULL
    if (!is.null(chosen$fw) && !is.null(chosen$rev)) {
        measure <- function() {
            amplicon_report(opti, template.df, settings, options$amplicon)
        }
        pairs <- gate(measure())
        both <- pairs$forward & pairs$reverse
        message("#  ", sum(both), " templates are covered by both directions, ",
            sum(both & pairs$amplicon_ok), " with an amplicon of ",
            amplicon_text(options$amplicon), ".")
        if (any(both & !pairs$amplicon_ok)) {
            warning(sum(both & !pairs$amplicon_ok), " templates are covered ",
                "by both directions but not within the allowed amplicon ",
                "length.", call. = FALSE)
        }
        reports$pairs <- pairs
    }
    opti <- update.opti.results(opti, settings, template.df)
    if (nrow(opti) > 0 && is.null(evaluation_state(opti))) {
        attr(opti, "evaluation") <- lazy_evaluation(opti, template.df,
            settings)
    }
    opti <- strip_internal_columns(opti)
    used <- stats::setNames(rep(list(settings), length(directions)),
        directions)
    list(opti = opti, used_constraints = used, all_results = list(opti),
        all_used_constraints = list(settings), filtered = reports,
        report = reports, score = reports$score)
}
