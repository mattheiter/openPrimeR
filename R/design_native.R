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
#' 1. All are provisional until E7-11.
#'
#' @return A named list.
#' @keywords internal
design_options <- function() {
    list(lambda = 0.3, beta = 0.1, alpha = 0.5, gate = -11, saturation = -15,
        mismatch.factor = 0.5, local.iterations = 100L, seed = 1L,
        exact.limit = 20L, warn.size = 20L)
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

# templates as the core reads them for one direction: the allowed regions
# counted on the strand that is searched
design_regions <- function(template.df, direction) {
    sequences <- core_sequences(
        stats::setNames(as.character(template.df$Sequence), template.df$ID),
        "template")
    width <- nchar(sequences)
    begin <- as.integer(template.df[[paste0("Allowed_Start_", direction)]]) - 1L
    end <- as.integer(template.df[[paste0("Allowed_End_", direction)]])
    if (direction == "rev") {
        mirrored <- width - end
        end <- width - begin
        begin <- mirrored
    }
    list(sequences = sequences, begin = begin, end = end)
}

#' Design of One Direction
#'
#' @param template.df Templates with their allowed regions.
#' @param direction \code{fw} or \code{rev}.
#' @param candidates A \code{Primers} object of candidates.
#' @param settings A \code{DesignSettings} object.
#' @param required.cvg Share of the templates to cover.
#' @param timeout Seconds.
#' @param max.primers Largest number of primers, 0 for none.
#' @param options The defaults of \code{\link{design_options}}.
#'
#' @return A list: \code{rows} (the chosen rows of \code{candidates}) and a
#' \code{report}.
#' @keywords internal
design_direction_native <- function(template.df, direction, candidates,
    settings, required.cvg = 1, timeout = Inf, max.primers = 0,
    options = design_options()) {
    column <- if (direction == "fw") "Forward" else "Reverse"
    sequences <- as.character(candidates[[column]])
    sequences[is.na(sequences)] <- ""
    pcr <- PCR(settings)
    # hard limits, the cheap ones first; the rest of the rows is not computed
    store <- session_store()
    rows <- rcpp_store_add(store$pointer, sequences)
    limits <- design_hard_limits(settings)
    gated <- store_tiered(store, limits, pcr, 37, rows, timeout)
    allowed <- sequences != "" & is.na(gated$failed)
    rejected <- table(gated$failed[sequences != "" & !is.na(gated$failed)])
    if (!any(allowed)) {
        report <- design_report(direction, nrow(candidates), 0, rejected, NULL,
            template.df)
        return(list(rows = integer(0), report = report))
    }
    deviations <- primer_deviations(sequences[allowed], settings)
    cost <- options$lambda * penalty_from_deviations(deviations, options$alpha)
    templates <- design_regions(template.df, direction)
    other <- conOptions(settings)
    mismatches <- other$allowed_mismatches
    coding <- NULL
    if (mismatches > 0) {
        coding <- template_coding(template.df, direction)
    }
    found <- rcpp_design_direction(sequences[allowed], templates$sequences,
        templates$begin, templates$end, direction == "rev",
        other$allowed_region_definition, as.integer(mismatches), 1,
        options$gate, pcr_concentrations(pcr), cost, options$beta,
        options$saturation, options$mismatch.factor, required.cvg, max.primers,
        options$local.iterations, options$seed, options$exact.limit,
        as.integer(coding$state), as.integer(coding$begin),
        as.integer(coding$phase), core_threads(), timeout)
    list(rows = which(allowed)[found$set],
        report = design_report(direction, nrow(candidates), sum(allowed),
            rejected, found, template.df))
}

# what the design says about itself: sizes, bound, subsets and what is left
design_report <- function(direction, candidates, allowed, rejected, found,
    template.df) {
    report <- list(direction = direction, candidates = candidates,
        allowed = allowed, rejected = rejected)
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
    max.primers = 0, cluster.mismatches = 2) {
    options <- design_options()
    directions <- if (mode.directionality == "both") c("fw", "rev") else
        mode.directionality
    lengths <- filters(settings)$primer_length
    region <- conOptions(settings)$allowed_region_definition
    chosen <- list()
    reports <- list()
    for (direction in directions) {
        message("# Design of the ", direction, " primers")
        candidates <- primer.df
        if (length(candidates) != 0) {
            column <- if (direction == "fw") "Forward" else "Reverse"
            candidates <- candidates[candidates[[column]] != "", ]
        } else {
            message("#  Candidates")
            candidates <- get_initial_primers(sample.name, template.df, lengths,
                direction, region, max.degen = max.degen,
                cluster.mismatches = cluster.mismatches)
        }
        result <- with_gate(options$gate, settings,
            design_direction_native(template.df, direction, candidates,
                settings, required.cvg, timeout, max.primers, options))
        reports[[direction]] <- result$report
        if (length(result$rows) > 0) {
            chosen[[direction]] <- candidates[result$rows, ]
        }
        message("#  ", length(result$rows), " primers, ",
            result$report$coverable %||% 0, " of ", nrow(template.df),
            " templates can be covered.")
        if (length(result$rows) > options$warn.size) {
            warning("The ", direction, " set has ", length(result$rows),
                " primers; sets of more than ", options$warn.size,
                " are hard to use in one multiplex reaction.",
                call. = FALSE)
        }
    }
    if (length(chosen) == 0) {
        warning("No primers could be designed with the current settings.")
        return(NULL)
    }
    opti <- Reduce(my_rbind, chosen)
    opti <- with_gate(options$gate, settings,
        check_constraints(opti, template.df, settings))
    opti <- update.opti.results(opti, settings, template.df)
    used <- stats::setNames(rep(list(settings), length(directions)),
        directions)
    list(opti = opti, used_constraints = used, all_results = list(opti),
        all_used_constraints = list(settings), filtered = reports,
        report = reports)
}

`%||%` <- function(a, b) {
    if (is.null(a)) b else a
}
