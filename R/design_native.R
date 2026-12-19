# Design on the core (ticket E7-09): candidates, hard limits, penalties, the
# coverage with the free energy gate, greedy selection and local search, and
# the report of what the design can reach. Forward and reverse primers go
# through the same function.

#' Provisional Defaults of the Design
#'
#' \code{lambda} is the strictness of the penalty, \code{beta} the weight of the
#' binding quality, \code{alpha} the weight of the worst deviation of a primer,
#' \code{gate} the free energy cutoff of the coverage in kcal/mol at the
#' annealing temperature \code{gate.temperature} (see \code{gate_cutoff}),
#' \code{gate.per.variant} how much lower it is for each factor e of variants
#' of a degenerate primer, \code{saturation} the number of kcal/mol below the
#' cutoff from which the binding quality is 1. \code{amplicon} is the allowed length of the amplicon (bp; \code{Inf}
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
#' \code{coverage.first.templates} is the number of templates from which the
#' selection starts on coverage alone, and \code{coverage.first.primers} the
#' size of such a set from which it stands (see \code{design_reweigh}).
#' \code{merge.delta} how much worse (in tolerance units of the penalty) a
#' degenerate merge of primers may be than the worst of them. \code{off.target}
#' is the free energy (kcal/mol, 37 degrees Celsius) from which a site outside
#' the allowed region counts as off-target binding, \code{off.target.margin}
#' how much weaker than on target such a site may bind and still count against
#' its primer (\code{\link{off_target_penalty}}), \code{off.target.length}
#' the longest product considered, \code{check.off.target} whether the
#' off-target binding is evaluated, repaired and scored at all (argument
#' \code{off.target} of \code{design_primers}), \code{off.target.candidates}
#' the number of replacements tried for one primer, \code{weak} the binding
#' quality below which a covered template counts as weakly covered, and
#' \code{exact} is whether the free energies of binding sites are those of
#' thal without a limit on the loops of a structure (setting
#' \code{exact_binding_energy}); if not, loops of up to \code{loop.approximate}
#' bases are allowed, and \code{gate.max.loop} is the limit a design uses.
#' \code{lambda.set} and \code{kappa} are the weights of the set score
#' (\code{\link{score_primer_set}}).
#'
#' These values are settings (ticket E9-19). The gate follows from the
#' annealing temperature and the primer concentration, and the others are
#' options of the settings (see \code{\link{ConstraintOptions}}); what a
#' settings object does not name takes the default.
#'
#' @param settings A \code{DesignSettings} object, or \code{NULL} for the
#' defaults.
#' @return A named list.
#' @keywords internal
design_options <- function(settings = NULL) {
    options <- list(lambda = 0.3, beta = 2, alpha = 0.5,
        gate = annealing_gate(),
        gate.temperature = default_annealing,
        gate.per.variant = gas_constant * (default_annealing + 273.15),
        exact = TRUE, gate.max.loop = 30L,
        loop.approximate = 10L, saturation = 4,
        mismatch.factor = 0.5, local.iterations = 100L, seed = 1L,
        exact.limit = 20L,
        max.per.reaction = default_max_per_reaction, amplicon = c(70L, 5000L),
        weight.from = 30L, weight.to = 50L, coverage.first.templates = 5000L,
        coverage.first.primers = 40L,
        cross.dimer = -11, cross.dimer.outer = -13,
        repair.dimers = TRUE, repair.candidates = 500L, merge.delta = 0.5,
        off.target = -9, off.target.margin = 3,
        off.target.length = 3000L, check.off.target = TRUE,
        off.target.candidates = 50L, weak = 0.25,
        lambda.set = 0.1, kappa = 0.25)
    if (is.null(settings)) {
        return(options)
    }
    given <- conOptions(settings)
    for (name in names(design_setting_names)) {
        value <- given[[design_setting_names[[name]]]]
        if (is.integer(options[[name]]) && length(value) == 1L &&
                is.numeric(value) && is.finite(value) &&
                abs(value) > .Machine$integer.max) {
            stop("'", design_setting_names[[name]], "' must be a whole ",
                "number of at most ", .Machine$integer.max, ", not ", value,
                ".", call. = FALSE)
        }
        if (name == "max.per.reaction" && length(value) == 1L &&
                is.numeric(value) && is.finite(value) &&
                value != round(value)) {
            stop("'max_primers_per_reaction' must be a whole number of at ",
                "least 1, not ", value, ".", call. = FALSE)
        }
        if (length(value) == 1L && is.numeric(value) && !is.na(value)) {
            options[[name]] <- if (is.integer(options[[name]])) {
                as.integer(value)
            } else {
                as.numeric(value)
            }
        }
    }
    # Earlier settings gave the free energy from which the quality is 1 (-15,
    # below a cutoff of -11): read such a value as the distance to that cutoff.
    if (is.finite(options$saturation) && options$saturation < 0) {
        options$saturation <- -11 - options$saturation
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
    options$gate.temperature <- gate_temperature(settings)
    options$gate.per.variant <- gate_per_variant(settings)
    exact <- as_flag(given$exact_binding_energy)
    if (!is.na(exact)) {
        options$exact <- exact
    }
    options$gate.max.loop <- if (options$exact) {
        30L
    } else {
        options$loop.approximate
    }
    check_design_options(options)
}

# A TRUE or FALSE setting, which a settings file holds as text or as 1 and 0;
# NA if it is not given.
as_flag <- function(value) {
    if (length(value) != 1L || is.na(value)) {
        return(NA)
    }
    if (is.logical(value)) {
        return(value)
    }
    if (is.numeric(value) && value %in% c(0, 1)) {
        return(value == 1)
    }
    text <- toupper(trimws(as.character(value)))
    if (text %in% c("TRUE", "FALSE")) {
        return(text == "TRUE")
    }
    stop("'exact_binding_energy' must be TRUE or FALSE, not '", value, "'.",
        call. = FALSE)
}

# The annealing temperature (Celsius) of the gate when the settings name no
# melting temperature range: the lower end of the range of the shipped settings
# (56) less 5.
default_annealing <- 51

# The primer concentration (mol/l) of the gate when the settings name none.
default_primer_concentration <- 2e-7

# R in kcal/(mol K)
gas_constant <- 0.0019872

# The names of the design values among the options of the settings.
design_setting_names <- c(lambda = "lambda", beta = "beta",
    saturation = "saturation", mismatch.factor = "mismatch_factor",
    merge.delta = "merge_delta", local.iterations = "local_iterations",
    seed = "seed", cross.dimer = "cross_dimer_cutoff",
    cross.dimer.outer = "cross_dimer_outer_cutoff",
    off.target = "off_target_cutoff", weak = "weak_coverage",
    lambda.set = "set_lambda", kappa = "set_kappa",
    max.per.reaction = "max_primers_per_reaction")

# the options of the settings that are no design values of their own
design_setting_extra <- c("amplicon_min", "amplicon_max",
    "exact_binding_energy")

#' The Free Energy Gate of the Coverage
#'
#' A binding site counts as coverage if the primer is bound to at least a
#' share \eqn{f} of it at the annealing temperature (\code{min_bound}, by
#' default 0.5: half is bound at the melting temperature, as the package
#' defines it). The free energy of the site at that temperature then is at most
#' \eqn{RT \ln(c (1 - f) / (4 f))} (kcal/mol), with the primer concentration
#' \eqn{c} as in the melting temperature of the package; the variants of a
#' degenerate primer share the concentration, so each one has \eqn{RT \ln v}
#' less. With \code{min_bound} 0 every site counts. The
#' annealing temperature is \code{annealing_temp} of the PCR conditions, or
#' else 5 degrees Celsius below the lower end of the melting temperature range
#' of the settings. Free energies that are reported stay at 37 degrees Celsius.
#'
#' @param settings A \code{DesignSettings} object.
#' @return \code{gate_temperature}: the annealing temperature in Celsius;
#' \code{gate_cutoff}: the cutoff in kcal/mol for a primer of one variant;
#' \code{gate_per_variant}: kcal/mol per natural logarithm of the number of
#' variants. \code{gate_min_bound}: the share of the site that has to be bound
#' (\code{min_bound} of the options of the settings, 0.5 if not given; 0 for
#' no gate at all).
#' @keywords internal
gate_temperature <- function(settings) {
    given <- given_annealing(settings)
    if (!is.na(given)) {
        return(given)
    }
    range <- tryCatch(constraints(settings)$melting_temp_range,
        error = function(e) NULL)
    lower <- suppressWarnings(as.numeric(range["min"]))
    if (length(lower) == 1L && is.finite(lower)) {
        return(lower - 5)
    }
    default_annealing
}

# the primer concentration of the settings in mol/l
gate_concentration <- function(settings) {
    value <- as.numeric(pcr_concentrations(PCR(settings))[6])
    if (length(value) == 1L && is.finite(value) && value > 0) {
        return(value)
    }
    default_primer_concentration
}

#' @rdname gate_temperature
#' @keywords internal
gate_min_bound <- function(settings) {
    value <- suppressWarnings(as.numeric(conOptions(settings)$min_bound))
    if (length(value) != 1L || is.na(value)) {
        return(0.5)
    }
    if (value < 0 || value >= 1) {
        stop("'min_bound' must be from 0 (no limit) to below 1, not ", value,
            ".", call. = FALSE)
    }
    value
}

#' @rdname gate_temperature
#' @keywords internal
gate_cutoff <- function(settings) {
    bound <- gate_min_bound(settings)
    if (bound == 0) {
        return(no_gate)
    }
    annealing_gate(gate_temperature(settings), gate_concentration(settings),
        bound)
}

#' @rdname gate_temperature
#' @keywords internal
gate_per_variant <- function(settings) {
    gas_constant * convert_temperature(gate_temperature(settings), "K")
}

# The cutoff in kcal/mol of a primer of one variant at `temperature` (Celsius)
# and the primer concentration (mol/l), for a share `bound` of the site bound.
annealing_gate <- function(temperature = default_annealing,
    concentration = default_primer_concentration, bound = 0.5) {
    gas_constant * convert_temperature(temperature, "K") *
        (log(concentration / 4) - stats::qlogis(bound))
}

# the cutoff that lets every site pass (min_bound 0)
no_gate <- 1000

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
    given <- options$max.per.reaction
    if (length(given) != 1L || is.na(given) || given < 1L ||
            given != round(given)) {
        stop("'max_primers_per_reaction' must be a whole number of at least ",
            "1.", call. = FALSE)
    }
    if (options$cross.dimer.outer > options$cross.dimer) {
        stop("'cross_dimer_outer_cutoff' (", options$cross.dimer.outer,
            ") must not be above 'cross_dimer_cutoff' (", options$cross.dimer,
            "): the outer cutoff is the one a swap may never introduce.",
            call. = FALSE)
    }
    for (name in c("gate.max.loop", "loop.approximate")) {
        value <- options[[name]]
        if (length(value) != 1L || !is.finite(value) || value < 2L ||
                value > 30L) {
            stop("'", name, "' must be a number from 2 to 30.", call. = FALSE)
        }
    }
    if (length(options$exact) != 1L || !is.logical(options$exact) ||
            is.na(options$exact)) {
        stop("'exact_binding_energy' must be TRUE or FALSE.", call. = FALSE)
    }
    if (length(options$saturation) != 1L || !is.finite(options$saturation) ||
            options$saturation <= 0) {
        stop("'saturation' is the number of kcal/mol below the cutoff of the ",
            "coverage gate from which binding counts fully; it must be ",
            "positive (a free energy such as -15 was the value of version 1).",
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
            text <- paste0("The design did not finish within the timeout of ",
                timeout, " seconds (stopped before: ", step, ").")
            stop(structure(class = c("openPrimeR_timeout", "error",
                "condition"), list(message = text, call = NULL)))
        }
        left
    }
}

# whether an error says that the time is over: of the deadline or of the core
is_timeout <- function(error) {
    inherits(error, c("openPrimeR_timeout", "openprimer::TimedOut"))
}

# The steps after the selection. A set exists by then, so a step for which no
# time is left is skipped and the design goes on without its result: `run`
# gives `otherwise` for it, and `skipped` the names of the skipped steps.
design_steps <- function(left) {
    skipped <- character(0)
    run <- function(step, code, otherwise = NULL) {
        tryCatch({
            left(step)
            code
        }, error = function(e) {
            if (!is_timeout(e)) {
                stop(e)
            }
            skipped <<- union(skipped, step)
            otherwise
        })
    }
    list(run = run, skipped = function() skipped,
        skip = function(step) skipped <<- union(skipped, step))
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

# The first hard limit that each candidate fails (NA if none). Self dimers and
# hairpins are those of the oligos with their tail, and a candidate is not
# rejected for what the tail does on its own; all else is of the binding part.
design_gate <- function(sequences, oligos, limits, tail, pcr, timeout) {
    if (length(sequences) == 0) {
        # nothing to check: an empty selection of rows would mean all rows
        return(list(failed = character(0)))
    }
    store <- session_store()
    check <- function(values, wanted) {
        rows <- rcpp_store_add(store$pointer, values)
        store_tiered(store, wanted, pcr, 37, rows, timeout)$failed
    }
    if (tail == "") {
        return(list(failed = check(sequences, limits)))
    }
    of.oligo <- intersect(names(limits), c("self_dimer", "hairpin"))
    of.binding <- setdiff(names(limits), of.oligo)
    failed <- rep(NA_character_, length(sequences))
    if (length(of.binding) > 0) {
        failed <- check(sequences, limits[of.binding])
    }
    rest <- which(is.na(failed) & sequences != "")
    if (length(of.oligo) > 0 && length(rest) > 0) {
        for (name in of.oligo) {
            lowest <- limits[[name]][1]
            if (!is.na(lowest)) {
                limits[[name]][1] <- min(lowest, tail_floor(tail, name, pcr))
            }
        }
        failed[rest] <- check(oligos[rest], limits[of.oligo])
    }
    list(failed = failed)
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
    # what dimers and hairpins see: the 5' tail and the binding part
    tail <- primer_tails(settings)[[direction]]
    oligos <- as.vector(join_tail(sequences, tail))
    gated <- design_gate(sequences, oligos, design_hard_limits(settings), tail,
        pcr, timeout)
    allowed <- sequences != "" & is.na(gated$failed)
    prep <- list(direction = direction, candidates = candidates,
        sequences = sequences, oligos = oligos, tail = tail,
        allowed = which(allowed),
        n.candidates = nrow(candidates), settings = settings,
        failed = gated$failed,
        # the coverage of the allowed candidates, found by the first run
        cache = new.env(parent = emptyenv()),
        rejected = table(gated$failed[sequences != "" & !is.na(gated$failed)]))
    if (!any(allowed)) {
        return(prep)
    }
    kept <- sequences[allowed]
    deviations <- primer_deviations(kept, settings, tails = tail)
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

# The annealing temperature that the user gave (the lowest of several), or NA.
given_annealing <- function(settings) {
    given <- suppressWarnings(as.numeric(PCR(settings)$annealing_temp))
    given <- given[!is.na(given)]
    if (length(given) > 0) min(given) else NA_real_
}

# With an annealing temperature Ta in the settings the lowest melting
# temperature of the set is Ta + 5 (the rule of thumb of the annealing
# temperature), so one window is explored instead of all: the one that starts
# at Ta + 5, or the lowest if the candidates start above it. If the highest
# window ends below Ta + 5 there is none to use and the design stops.
annealing_windows <- function(windows, settings, offset = 5) {
    given <- given_annealing(settings)
    if (is.na(given)) {
        return(windows)
    }
    wanted <- given + offset
    top <- max(windows$to)
    if (top < wanted) {
        stop("The annealing temperature of ", given, " C needs primers that ",
            "melt at ", wanted, " C or higher, but the candidates melt up ",
            "to ", round(top, 1), " C at most. Lower the annealing ",
            "temperature or remove it from the settings.", call. = FALSE)
    }
    from <- max(wanted, min(windows$from))
    chosen <- which.min(abs(windows$from - from))
    if (windows$from[chosen] > wanted + 1) {
        say("The candidates start at ", round(min(windows$from), 1),
            " C, above the ", wanted, " C that the annealing temperature of ",
            given, " C suggests; the melting window starts there.")
    }
    range <- tryCatch(constraints(settings)$melting_temp_range,
        error = function(e) NULL)
    lower <- suppressWarnings(as.numeric(range["min"]))
    if (length(lower) == 1L && is.finite(lower) && lower < wanted - 0.5) {
        say("The melting temperature range of the settings starts at ",
            lower, " C, below the ", wanted, " C of the annealing ",
            "temperature of ", given, " C; the set follows the annealing ",
            "temperature.")
    }
    windows[chosen, , drop = FALSE]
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
    # the last window ends at the highest temperature, not below it
    from <- unique(c(seq(floor(low), high - diff, by = step), high - diff))
    annealing_windows(data.frame(from = from, to = from + diff), settings)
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
            as.integer(options$gate.max.loop),
            pcr_concentrations(PCR(prep$settings)),
            options$gate - options$saturation, options$mismatch.factor,
            convert_temperature(options$gate.temperature, "K"),
            options$gate.per.variant, as.integer(prep$coding$state),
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
    select <- function(beta) {
        # every selection gets what is left of the time, not what was left
        # before the first one
        left <- max(0, timeout - (proc.time()[["elapsed"]] - started))
        rcpp_design_select(coverage, prep$cost, beta, required.cvg,
            max.primers, local.iterations, options$seed, options$exact.limit,
            targets, if (is.null(universe)) logical(0) else universe,
            !is.null(windows), core_threads(), left)
    }
    design_reweigh(select, options, required.cvg, prior,
        coverage.first = length(prep$templates$sequences) >=
            options$coverage.first.templates)
}

# The weight of the binding quality (beta) when a set is large. A set that is
# expected to have fewer primers than `weight.from` is designed as it is. From
# there the weight falls linearly to zero at `weight.to` primers, where only
# coverage counts: a large set is the risk, and a strong binding quality costs
# coverage (ticket E9-31). The expected size includes the primers `prior` of the
# other direction.
design_beta <- function(size, options) {
    span <- max(1, options$weight.to - options$weight.from)
    share <- min(1, max(0, (size - options$weight.from) / span))
    options$beta * (1 - share)
}

# The selection of each window with the weight that fits its size.
# `select(beta)` gives a result for every window. The selection runs with the
# full weight and, if the set calls for it, again with the lower one; the
# better result is kept: more templates up to the target, then fewer primers,
# then the first.
#
# With `coverage.first` (many templates, ticket P01-16), a selection on
# coverage alone runs before: it needs no binding qualities and so costs
# little, and it tells whether the set is large. If every window then has
# `coverage.first.primers` or more (halfway between `weight.from` and
# `weight.to`; the full selection gives a larger set) and reaches the required
# coverage, these results stand. Small inputs do not start like this, because
# the coverage-only set can differ from the full-weight one, and small inputs
# keep the sets they always had. The picks of a selection do not depend on which
# pairs an earlier one decided (core tests "a gate on demand selects what a
# gate of every pair selects"); only the reported lower bound can.
design_reweigh <- function(select, options, required.cvg, prior,
    coverage.first = FALSE) {
    wanted <- function(r) ceiling(required.cvg * r$coverable - 1e-9)
    sizes <- function(found) {
        prior + vapply(found, function(r) length(r$set), numeric(1))
    }
    weights <- function(found) {
        vapply(sizes(found), design_beta, numeric(1), options = options)
    }
    # what the report says about a result: the weight it was selected with, and
    # the set of the full weight if there was one
    described <- function(r, beta, first = NULL) {
        r$beta <- beta
        r$first_size <- if (is.null(first)) NA_integer_ else length(first$set)
        r$first_covered <- if (is.null(first)) {
            NA_integer_
        } else {
            sum(first$covered)
        }
        r
    }
    plain <- NULL
    if (coverage.first && options$beta > 0) {
        plain <- select(0)
        interrupted <- any(vapply(plain, function(r) {
            identical(r$stop, "interrupted")
        }, logical(1)))
        complete <- all(vapply(plain, function(r) {
            sum(r$covered) >= wanted(r)
        }, logical(1)))
        large <- all(sizes(plain) >= options$coverage.first.primers)
        if (interrupted || (complete && large)) {
            return(lapply(plain, described, beta = 0))
        }
    }
    first <- select(options$beta)
    beta <- weights(first)
    found <- lapply(first, function(r) described(r, options$beta, r))
    if (all(beta >= options$beta)) {
        return(found)
    }
    # one repeat for all windows at the lowest weight needed
    second <- if (min(beta) <= 0 && !is.null(plain)) {
        plain
    } else {
        select(min(beta))
    }
    for (i in seq_along(first)) {
        if (beta[i] >= options$beta) {
            next
        }
        a <- first[[i]]
        b <- second[[i]]
        got <- function(r) min(sum(r$covered), wanted(a))
        better <- got(b) > got(a) ||
            (got(b) == got(a) && length(b$set) < length(a$set))
        if (better) {
            found[[i]] <- described(b, min(beta), a)
        }
    }
    found
}

# The share of a window that lies inside the target range of the melting
# temperatures (the constraint, not the wider limits): 1 for a window inside
# it, 0 for one outside.
window_overlap <- function(windows, target) {
    if (is.null(target) || !all(c("min", "max") %in% names(target))) {
        return(rep(1, nrow(windows)))
    }
    width <- pmax(windows$to - windows$from, 1e-9)
    inside <- pmin(windows$to, target[["max"]]) -
        pmax(windows$from, target[["min"]])
    pmax(0, inside) / width
}

# the window whose sets cover most templates; among those the one that lies
# most inside the target range of the melting temperatures, then the one with
# the fewest primers, then the one that costs least. The range is what the
# user wants, so a window below it must not win by saving a primer.
design_best_window <- function(explored, n, windows = NULL, target = NULL) {
    overlap <- if (is.null(windows)) rep(1, n) else
        window_overlap(windows, target)
    score <- vapply(seq_len(n), function(i) {
        covered <- Reduce(`&`, lapply(explored, function(e) e[[i]]$covered))
        sizes <- vapply(explored, function(e) length(e[[i]]$set), numeric(1))
        costs <- vapply(explored, function(e) e[[i]]$cost, numeric(1))
        c(sum(covered), overlap[i], sum(sizes), sum(costs))
    }, numeric(4))
    best <- 1
    for (i in seq_len(n)[-1]) {
        a <- score[, i]
        b <- score[, best]
        later <- function(x, y, smaller = FALSE) {
            # TRUE if a is better than b on this key, FALSE if worse, NA if tie
            if (abs(x - y) <= 1e-12) NA else if (smaller) x < y else x > y
        }
        keys <- list(later(a[1], b[1]), later(a[2], b[2], FALSE),
            later(a[3], b[3], TRUE), later(a[4], b[4], TRUE))
        decided <- Filter(Negate(is.na), keys)
        if (length(decided) > 0 && isTRUE(decided[[1]])) {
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

# The same with their 5' tails, as dimers see them.
design_oligos <- function(state, direction) {
    prep <- state$preps[[direction]]
    prep$oligos[prep$allowed[state$founds[[direction]]$set]]
}

# Free energies of all pairs of the sets.
design_dimer_pairs <- function(state, pcr) {
    directions <- names(state$founds)
    sequences <- lapply(directions, function(d) design_oligos(state, d))
    names(sequences) <- directions
    if (length(state$partners$oligos) > 0) {
        sequences$partner <- state$partners$oligos
    }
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
    sequences <- c(unlist(lapply(names(state$founds), function(d) {
        design_oligos(state, d)
    })), state$partners$oligos)
    rest <- sequences[ifelse(first, pairs$b[mine], pairs$a[mine])]
    new <- rep(prep$oligos[prep$allowed[batch]], each = length(mine))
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
        design_in_window(prep, window), options$repair.candidates,
        core_threads(), timeout)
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
        bad <- pairs[repairable_pairs(pairs, cutoff), , drop = FALSE]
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
            if (direction == "partner") {
                next
            }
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

# which pairs of a set are below the cutoff and have a primer to replace
repairable_pairs <- function(pairs, cutoff) {
    which(!is.na(pairs$energy) & pairs$energy < cutoff &
            !(pairs$owner_a == "partner" & pairs$owner_b == "partner"))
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
