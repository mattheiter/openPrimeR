############
# Evaluation functions for determining whether constraints are fulfilled
#############

#' Application of Constraints
#'
#' Checks whether the input values are within the specified limits.
#'
#' @param gc.ratio.fw Forward values.
#' @param gc.ratio.rev Reverse values.
#' @param min.GC Minimal allowed value.
#' @param max.GC Maximal allowed value.
#' @param fw.idx Indices of forward values to consider.
#' @param rev.idx Indices of reverse values to consider.
#' @param mode.directionality Direction of primers
#' @return Data frame with \code{TRUE} for values fulfilling the constraints, 
#' \code{FALSE} otherwise.  Also returns \code{FALSE} if a data point is not available.
#' @keywords internal
apply_constraint <- function(gc.ratio.fw, gc.ratio.rev, min.GC, max.GC, fw.idx, rev.idx, 
    mode.directionality = c("fw", "rev", "both")) {
    if (length(min.GC) == 0 && length(max.GC) == 0) {
        return(data.frame(rep(TRUE, length(gc.ratio.fw))))
    }
    if (length(min.GC) != 0 && is.na(min.GC)) {
        min.GC <- numeric(0)
    }
    if (length(max.GC) != 0 && is.na(max.GC)) {
        max.GC <- numeric(0)
    }
    if (length(min.GC) != 0 && length(max.GC) != 0) {
        s <- min.GC
        e <- max.GC
    } else if (length(min.GC) == 0) {
        s <- -Inf
        e <- max.GC
    } else {
        s <- min.GC
        e <- Inf
    }
    result <- rep(TRUE, length(gc.ratio.fw))
    r.fw <- gc.ratio.fw[fw.idx] >= s & gc.ratio.fw[fw.idx] <= e
    res.fw <- rep(TRUE, length(gc.ratio.fw))
    if (length(fw.idx) != 0) {
        # only take constraint values if input was given (!= '') as determined by fw.idx
        res.fw[fw.idx] <- r.fw
    }
    r.rev <- gc.ratio.rev[rev.idx] >= s & gc.ratio.rev[rev.idx] <= e
    res.rev <- rep(TRUE, length(gc.ratio.rev))
    if (length(rev.idx) != 0) {
        res.rev[rev.idx] <- r.rev
    }
    # ensure that not avaialable values are FALSE
    res.rev[is.na(res.rev)] <- FALSE
    res.fw [is.na(res.fw)] <- FALSE
    if (mode.directionality == "both") {
        res <- data.frame(Forward = res.fw, Reverse = res.rev)
    } else if (mode.directionality == "fw") {
        res <- data.frame(Forward = res.fw)
    } else {
        res <- data.frame(Reverse = res.rev)
    }
    return(res)
}
#' Computation of Constraints.
#'
#' Computes the specified constraints for the input primers.
#'
#' @param primer.df Primer data frame.
#' @param mode.directionality Primer directionality.
#' @param template.df Template data frame.
#' @param settings A \code{DesignSettings} object.
#' @param active.constraints Strings giving the constraints that are to be computed.
#' @param no.structures Whether dimer structures shall be computed.
#' @param updateProgress Progress callback function for shiny.
#' @return A data frame with columns for each constraint in \code{active.constraints}.
#' @keywords internal
compute_constraints <- function(primer.df, mode.directionality = c("fw", "rev", "both"), template.df, settings,
    active.constraints = c("primer_coverage", "primer_length",
                            "gc_clamp", "gc_ratio", "no_runs", "no_repeats", "self_dimerization", 
                            "cross_dimerization", "melting_temp_range", 
                            "melting_temp_diff", "secondary_structure"),
    no.structures = FALSE, updateProgress = NULL,
    site.columns = FALSE) {
    if (length(active.constraints) == 0) {
        return(NULL)
    }
    ###################
    # retrieve settings
    primer_conc <- PCR(settings)$primer_concentration
    template_conc <- PCR(settings)$template_concentration
    na_salt_conc <- PCR(settings)$Na_concentration
    mg_salt_conc <- PCR(settings)$Mg_concentration
    k_salt_conc <- PCR(settings)$K_concentration
    tris_salt_conc <- PCR(settings)$Tris_concentration
    dntp_conc <- pcr_concentrations(PCR(settings))[5]
    annealing.temp <- PCR(settings)$annealing_temp
    if (length(annealing.temp) == 1) {
        # ensure that every primer has an individual annealing temperature
        annealing.temp <- rep(annealing.temp, nrow(primer.df))
    }
    allowed.mismatches <- conOptions(settings)$allowed_mismatches
    allowed.region.definition <- conOptions(settings)$allowed_region_definition 
    ##################
    if (length(active.constraints) != 0) { # don't match if there are no constraints
        active.constraints <- match.arg(active.constraints, several.ok = TRUE)
    }
    if (length(mode.directionality) == 0) {
        stop("Please supply the 'mode.directionality' argument.")
    }
    mode.directionality <- match.arg(mode.directionality)
    # Note: only place values with different names than original constraints arising from active constraints directly here (e.g.
    # with the same name as constraints. others will be removed.  store all
    # constraint results in 'constraint.values'
    constraint.values <- data.frame(#mean_primer_efficiency = numeric(nrow(primer.df)),
        primer_length_fw = numeric(nrow(primer.df)), primer_length_rev = numeric(nrow(primer.df)), 
        gc_clamp_fw = numeric(nrow(primer.df)), gc_clamp_rev = numeric(nrow(primer.df)), 
        gc_ratio_fw = numeric(nrow(primer.df)), gc_ratio_rev = numeric(nrow(primer.df)), 
        no_repeats_fw = numeric(nrow(primer.df)), no_repeats_rev = numeric(nrow(primer.df)), 
        no_runs_fw = numeric(nrow(primer.df)), no_runs_rev = numeric(nrow(primer.df)))
    original.cols <- colnames(constraint.values)
    melting.temps <- NULL  # required for specificity
    if ("melting_temp_range" %in% active.constraints || "melting_temp_diff" %in% active.constraints) {
        # melting temperature
        if (is.function(updateProgress)) {
            detail <- "melting temp"
            updateProgress(1/length(active.constraints), detail, "inc")
        }
        # melting temperature T_m:
        melting.temps <- compute_melting_temps(primer.df, primer_conc, 
                na_salt_conc, mg_salt_conc, k_salt_conc, 
                tris_salt_conc, mode.directionality, dntp_conc)
        # update melting temp
        primer.df$melting_temp <- melting.temps$melting_temp
        # prevent an error due to cbind with data frame is empty
        if (length(constraint.values) == 0) {
            constraint.values <- melting.temps
        } else {
            constraint.values <- cbind(constraint.values, melting.temps)
        }
    }
    if ("primer_coverage" %in% active.constraints) {
        # covered templates by primers
        if (is.function(updateProgress)) {
            detail <- "primer coverage"
            updateProgress(1/length(active.constraints), detail, "inc")
        }
        # evaluate primer cvg first to have coverage data all constraints (specificity)
        cvg.df <- evaluate_primer_cvg(template.df, primer.df, mode.directionality, settings, updateProgress, site.columns)
        # update primer df with coverage (might be needed for other constraints).
        primer.df <- update.constraint.values(primer.df, cvg.df)
        constraint.values <- cbind(constraint.values, cvg.df)
    }
    if ("primer_length" %in% active.constraints) {
        # length of primers
        if (is.function(updateProgress)) {
            detail <- "primer length"
            updateProgress(1/length(active.constraints), detail, "inc")
        }
        # should already be computed in the input, no computation necessary
        if (!"primer_length_fw" %in% colnames(primer.df)) {
            stop("The primer lengths are not computed: column primer_length_fw is missing.")
        }
        constraint.values$primer_length_fw <- primer.df$primer_length_fw
        constraint.values$primer_length_rev <- primer.df$primer_length_rev
    }
    # constraints that follow from the sequence, by their native property
    properties <- c(gc_clamp = "gc_clamp", gc_ratio = "gc_ratio",
                    no_repeats = "repeats", no_runs = "runs")
    properties <- properties[names(properties) %in% active.constraints]
    if (length(properties) != 0) {
        # from the store of the session: computed once for every sequence
        wanted <- c("length", "gc_clamp", "gc_ratio", "runs", "repeats")
        values <- list(
            fw = primer_properties(primer.df$Forward, wanted, PCR(settings)),
            rev = primer_properties(primer.df$Reverse, wanted, PCR(settings)))
        for (constraint in names(properties)) {
            if (is.function(updateProgress)) {
                detail <- gsub("_", " ", constraint)
                updateProgress(1/length(active.constraints), detail, "inc")
            }
            for (direction in names(values)) {
                constraint.values[[paste(constraint, direction, sep = "_")]] <-
                    values[[direction]][[properties[[constraint]]]]
            }
        }
    }
    # hairpins and dimers are those of the whole oligos, tails included
    whole <- primer.df
    structural <- c("secondary_structure", "self_dimerization",
        "cross_dimerization")
    if (any(structural %in% active.constraints)) {
        whole <- whole_oligos(primer.df, settings)
        report_cut(attr(whole, "cut"))
    }
    # get secondary structures
    if ("secondary_structure" %in% active.constraints) {
        # primer secondary structures
        if (is.function(updateProgress)) {
            detail <- "secondary structure"
            updateProgress(1/length(active.constraints), detail, "inc")
        }
        # hairpins, like dimers, are stated at 37 degrees Celsius
        structs <- compute_secondary_structures(whole, mode.directionality,
            37, PCR(settings))
        if (length(constraint.values) == 0) {
            constraint.values <- structs
        } else {
            constraint.values <- cbind(constraint.values, structs)
        }
    }
    if ("self_dimerization" %in% active.constraints) {
        if (is.function(updateProgress)) {
            detail <- "self dimerization"
            updateProgress(1/length(active.constraints), detail, "inc")
        }
        self.dimer.df <- compute_all_self_dimers_frontend(whole, primer_conc, 
            na_salt_conc, mg_salt_conc, k_salt_conc, tris_salt_conc, annealing.temp, no.structures = no.structures,
            dntp_conc = dntp_conc)
        if (length(self.dimer.df) != 0) {
            # we don't have any column entries when there's nothing to report ..
            if (length(constraint.values) == 0 || nrow(constraint.values) == 0) {
                constraint.values <- self.dimer.df
            } else {
                constraint.values <- cbind(constraint.values, self.dimer.df)
            }
        }
    }
    if ("cross_dimerization" %in% active.constraints) {
        if (is.function(updateProgress)) {
            detail <- "cross dimerization"
            updateProgress(1/length(active.constraints), detail, "inc")
        }
        cross.dimer.df <- compute_all_cross_dimers_frontend(whole, primer_conc, 
            na_salt_conc, mg_salt_conc, k_salt_conc, tris_salt_conc, annealing.temp, no.structures = no.structures,
            dntp_conc = dntp_conc)
        if (length(cross.dimer.df) != 0) {
            # no entries in constraint.values when there's nothing to report ...
            if (length(constraint.values) == 0 || nrow(constraint.values) == 0) {
                constraint.values <- cross.dimer.df
            } else {
                constraint.values <- cbind(constraint.values, cross.dimer.df)
            }
        }
    }
    # remove all 'constraint.values' that that were not actually computed
    keep.idx.a <- which(!(colnames(constraint.values) %in% original.cols))
    keep.idx.b <- unlist(lapply(active.constraints, function(x) grep(x, colnames(constraint.values))))
    keep.idx.c <- unlist(lapply(names(cvg_constraints(settings)), function(x) grep(x, colnames(constraint.values)))) # retain cvg constraint values
    #print("to keep:")
    #print(colnames(constraint.values[keep.idx.a]))
    keep.idx <- union(keep.idx.a, c(keep.idx.b, keep.idx.c))
    #print(colnames(constraint.values)[keep.idx])
    constraint.values <- constraint.values[, keep.idx, drop = FALSE]
    return(constraint.values)
}

#' Update of Primer Constraints.
#'
#' Updates the input primer data frame with the computed constraint values.
#'
#' @param constraint.df Primer data frame.
#' @param constraint.values Data frame with computed constraint values.
#' @return A primer data frame with updated columns.
#' @keywords internal
update.constraint.values <- function(constraint.df, constraint.values) {
    # update/insert computed constraint.values into constraint.df
    if (length(constraint.values) != 0) {
        idx.replace <- which(colnames(constraint.values) %in% colnames(constraint.df))
        idx.add <- which(!(colnames(constraint.values) %in% colnames(constraint.df)))
        if (length(idx.replace) != 0) {
            constraint.df[, colnames(constraint.values)[idx.replace]] <- constraint.values[, 
                idx.replace]
        }
        if (length(idx.add) != 0) {
            constraint.df[, colnames(constraint.values)[idx.add]] <- constraint.values[, 
                idx.add]
        }
    }
    return(constraint.df)
}
#' Evaluate the Constraints and the Coverage of a Primer Set
#'
#' Evaluates the physicochemical constraints of the settings and determines which
#' templates the primers cover. The evaluation is attached to the primers that
#' are returned; read it with \code{\link{set_summary}},
#' \code{\link{primer_coverage}}, \code{\link{template_coverage}},
#' \code{\link{binding_events}} and \code{\link{constraint_values}}.
#'
#' @param primer.df A \code{Primers} object containing the primers
#' whose properties are to be checked.
#' @param template.df A \code{Templates} object containing the
#' template sequences corresponding to \code{primer.df}.
#' @param settings A \code{DesignSettings} object containing the
#' constraints that are to be considered.
#' The path or the name of a settings file works too; without settings, the
#' stored configuration of \code{setup_wizard} or else the settings shipped with
#' the package are used, and a message says which.
#' @param active.constraints A subset of the constraint identifiers
#' provided by \code{settings} that are to be checked
#' for fulfillment. By default \code{active.constraints} is \code{NULL} such
#' that
#' all constraints found in \code{settings} are evaluated. Otherwise,
#' only the constraints specified via \code{active.constraints}
#' that are available in \code{settings} are considered.
#' @param to.compute.constraints Constraints that are to be computed.
#' By default, \code{to.compute.constraints} is set to \code{NULL} such that
#' all \code{active.constraints} are computed. If \code{to.compute.constraints}
#' is a subset of \code{active.constraints}, all constraints specified
#' via \code{active.constraints} are evaluated for fulfillment,
#' but only the constraints in \code{to.compute.constraints} are newly
#' calculated.
#' @param for.shiny Whether the output of the function shall be
#' formatted as HTML. The default setting is \code{FALSE}.
#' @param updateProgress Deprecated: a progress callback of the Shiny frontend,
#' which is no longer maintained. \code{NULL} by default.
#' @param score Whether to compute the score of the whole set, as
#' \code{design_primers} reports it for a design (coverage, penalty of the
#' primers, binding quality and the worst cross dimer and off-target site). It
#' takes more time and is off by default. The size term of the score needs the
#' lower bound of a design and is not part of it for a given set.
#' @param pools Pools to evaluate, or \code{NULL} (default): the primers that
#' are mixed in one reaction each. Either a data frame with the columns
#' \code{pool} and \code{primer} (the ID; a primer can be in several pools),
#' or a named list of \code{Primers} objects, one per pool, in which case
#' \code{primer.df} can be left out; or \code{"auto"} to divide a set of more
#' than \code{max_primers_per_reaction} primers into pools as
#' \code{\link{design_primers}} does. Read the result with
#' \code{\link{pool_summary}}.
#' @rdname check_constraints
#' @name check_constraints
#' @aliases check_constraints
#' @details
#' When the optional argument
#' \code{active.constraints} is supplied to \code{check_constraints}, 
#' only a subset of the constraints
#' provided in \code{settings} is evaluated. Only constraints that
#' are defined in \code{settings} can be computed. For a detailed
#' description of all possible constraints and their options, please
#' consider the \code{\link{ConstraintSettings}} documentation.
#'
#' If the templates have no binding region for a direction of the primers, the
#' whole template is taken as the binding region, with a warning (see
#' \code{\link{assign_binding_regions}}).
#'
#' @param v1.columns Whether to keep the comma-separated columns of version 1
#' on the binding sites (\code{Covered_Seqs}, \code{Nbr_of_mismatches_fw},
#' \code{Basic_*}, \code{Off_*} and others). They are deprecated: the sites are
#' in \code{\link{binding_events}}. Sets with more than a million binding sites
#' keep the columns, because their evaluation is not built.
#' @export
#' @examples
#' 
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' settings.xml <- example_file("C_Taq_PCR_high_stringency.xml")
#' settings <- read_settings(settings.xml)
#' # Check GC clamp and number of runs for all primers:
#' constraint.df <- check_constraints(primer.df, template.df, 
#'                      settings, active.constraints = c("gc_clamp", "no_runs"))
#' # Summarize the evaluation results
#' summary(constraint.df)
check_constraints <- function(primer.df, template.df = NULL, settings = NULL,
    active.constraints = names(constraints(settings)),
    to.compute.constraints = active.constraints, for.shiny = FALSE, updateProgress = NULL,
    score = FALSE, v1.columns = FALSE, pools = NULL) {
    if (isTRUE(for.shiny)) {
        deprecate_v2("The argument 'for.shiny'", "There is no replacement.")
    }
    deprecate_progress(updateProgress)
    if (is_pool_list(pools)) {
        combined <- combine_pools(pools, if (!missing(primer.df)) primer.df)
        primer.df <- combined$primers
        pools <- combined$pools
    }
    given <- unpack_design(primer.df, template.df, settings)
    primer.df <- given$primers
    template.df <- given$templates
    settings <- use_settings(given$settings)
    if (length(settings) == 0 || !is(settings, "DesignSettings")) {
        stop("check_constraints: Please provide a 'DesignSettings' object for 'settings'.")
    }
    if (!is(primer.df, "Primers")) {
        hint <- if (is.null(primer.df)) {
            paste0(" (it is NULL: design_primers() returns NULL when no ",
                "primer passes the limits of the settings)")
        } else {
            ""
        }
        stop("Please input a 'Primers' object for 'primer.df'", hint, ".")
    }
    if (!is(template.df, "Templates")) {
        stop("Please input a valid 'Templates' object for 'template.df'.")
    }
    if (nrow(template.df) == 0) {
        stop("The template set is empty: there is nothing to evaluate the ",
            "primers on.", call. = FALSE)
    }
    check_partner_ids(primer.df)
    # "auto" divides the set as design_primers() does
    divide <- identical(pools, "auto")
    if (!is.null(pools) && !divide) {
        pools <- check_pools(pools, primer.df)
    }
    # primers that were entered with their tail keep their binding part
    tails <- primer_tails(settings)
    if (has_tails(tails)) {
        say("5' tails (not binding the templates): ", tail_text(tails), ".")
        untailed <- strip_tails(primer.df, tails)
        report_stripped(untailed)
        primer.df <- untailed$primers
        for (finding in tail_findings(tails, settings)) {
            warning(finding, call. = FALSE)
        }
    }
    hint_unset_tail(primer.df, tails)
    template.df <- evaluation_regions(template.df, primer.df)
    # the properties are those of all primers, partners included
    mode.directionality <- sequence_mode(primer.df)
    # only allow active.constraints for which a setting exists
    ok.constraints <- active.constraints %in% names(constraints(settings))
    bad.constraints <- which(!ok.constraints)
    if (length(bad.constraints) != 0) {
        warning("The following constraints were not found in 'settings' and excluded: \n",
                paste0(active.constraints[bad.constraints], collapse = ", ")) 
    }
    active.constraints <- active.constraints[ok.constraints]
    if (is.null(to.compute.constraints)) {
        # if NULL, compute all constraints
        to.compute.constraints <- active.constraints
    }
    to.compute.constraints <- to.compute.constraints[to.compute.constraints %in% active.constraints]
    if (length(active.constraints) == 0) {
        # nothing to check/compute
        warning("No 'active.constraints' available: no constraints checked!")
        primer.df$constraints_passed <- rep(TRUE, nrow(primer.df))
        return(primer.df)
    }
    PCR.settings <- PCR(settings)
    other.settings <- conOptions(settings)
    constraint.values <- compute_constraints(primer.df, mode.directionality, template.df, settings,
        to.compute.constraints, 
        updateProgress = updateProgress, site.columns = isTRUE(v1.columns))
    constraint.df <- update.constraint.values(primer.df, constraint.values)  # update constraint.df with computed values
    eval <- eval_constraints(constraint.df, constraints(settings), active.constraints, 
        mode.directionality, primer.df)
    idx.replace <- which(colnames(eval) %in% colnames(constraint.df))
    idx.add <- which(!(colnames(eval) %in% colnames(constraint.df)))
    if (length(idx.replace) != 0) {
        constraint.df[, colnames(eval)[idx.replace]] <- eval[, idx.replace]
    }
    if (length(idx.add) != 0) {
        constraint.df[, colnames(eval)[idx.add]] <- eval[, idx.add]
    }
    if (length(eval) != 0) {
        not.fulfilled.idx <- which(apply(eval, 1, function(x) any(!x, na.rm = TRUE)))
    } else {
        not.fulfilled.idx <- NULL  # everything fulfilled if there's nothing to check ..
    }
    constraint.pass <- rep(TRUE, nrow(constraint.df))
    constraint.pass[not.fulfilled.idx] <- FALSE
    constraint.df$constraints_passed <- constraint.pass
    partner <- is_partner(constraint.df)
    if (any(partner)) {
        # a partner has no coverage, and nothing that follows from it
        for (column in intersect(c("primer_coverage", "Coverage_Ratio",
                "mean_annealing_DeltaG", "EVAL_primer_coverage"),
                colnames(constraint.df))) {
            constraint.df[partner, column] <- NA
        }
        for (note in partner_melting_note(constraint.df, settings)) {
            warning(note, call. = FALSE)
        }
    }
    if (isTRUE(v1.columns)) {
        deprecate_v2("The argument 'v1.columns'",
            "Read the binding sites with binding_events() and v1_columns().")
    }
    attr(constraint.df, "evaluation") <- lazy_evaluation(constraint.df,
        template.df, settings)
    # the score and the pools share what is computed for all primers
    if (isTRUE(score) || !is.null(pools)) {
        shared <- score_parts(constraint.df, template.df, settings)
    }
    if (isTRUE(score)) {
        attr(constraint.df, "score") <- set_score(constraint.df, template.df,
            settings, parts = shared)
    }
    if (divide) {
        pools <- assign_pools(shared, shared$options$max.per.reaction)
        if (is.null(pools)) {
            say("The set was not divided: it fits into one reaction of at ",
                "most ", shared$options$max.per.reaction, " primers.")
        }
    }
    if (!is.null(pools)) {
        attr(constraint.df, "pools") <- evaluate_pools(shared, pools)
    }
    note_no_coverage(constraint.df, template.df)
    constraint.df <- strip_internal_columns(constraint.df, v1.columns)
    return(constraint.df)
}

# partners are told apart from the primers of the set by their names
check_partner_ids <- function(primers) {
    partner <- is_partner(primers)
    if (!any(partner)) {
        return(invisible(NULL))
    }
    if (all(partner)) {
        stop_only_partners()
    }
    clash <- intersect(as.character(primers$ID)[partner],
        as.character(primers$ID)[!partner])
    if (length(clash) > 0) {
        stop("A partner has the name of a primer of the set: ",
            paste(clash, collapse = ", "), ".", call. = FALSE)
    }
    invisible(NULL)
}

# Tells why a set that covers nothing may do so: coverage counts the sites
# inside the binding region only.
note_no_coverage <- function(primers, templates) {
    covered <- primers$primer_coverage
    if (nrow(primers) == 0 || nrow(templates) == 0 || is.null(covered) ||
        any(covered != 0, na.rm = TRUE)) {
        return(invisible(NULL))
    }
    say("No primer covers a template. Only binding sites inside the ",
        "binding region count as coverage (version 1 also counted sites ",
        "outside it, with 'allowed_other_binding_ratio', which is gone). ",
        "Check the region with validate_binding_regions() and widen it with ",
        "assign_binding_regions(), or raise 'allowed_mismatches'.")
    invisible(NULL)
}


# The columns of a primer data frame that hold the value of a constraint.
constraint_value_columns <- list(primer_coverage = "primer_coverage",
    primer_length = c("primer_length_fw", "primer_length_rev"),
    gc_clamp = c("gc_clamp_fw", "gc_clamp_rev"),
    gc_ratio = c("gc_ratio_fw", "gc_ratio_rev"),
    no_runs = c("no_runs_fw", "no_runs_rev"),
    no_repeats = c("no_repeats_fw", "no_repeats_rev"),
    self_dimerization = "Self_Dimer_DeltaG",
    cross_dimerization = "Cross_Dimer_DeltaG",
    melting_temp_range = "melting_temp",
    melting_temp_diff = "melting_temp_diff",
    secondary_structure = "Structure_deltaG",
    annealing_DeltaG = "annealing_DeltaG",
    stop_codon = "stop_codon",
    substitution = "substitution",
    terminal_mismatch_pos = "terminal_mismatch_pos")

#' Retrive Constraint Indices.
#'
#' Gets the index of the required constraint columns in the primer data frame.
#' 
#' @param active.constraints The names of the constraints for which to find the indices in \code{constraint.df}.
#' @param constraint.df The primer data frame where the \code{active.constraints} should be found.
#' @return Indices of \code{active.constraints} in \code{constraint.df}.
#' @keywords internal
get_constraint_value_idx <- function(active.constraints, constraint.df) {
    # important: mapping from constraints to entries in constraint.df
    CONSTRAINTS.TO.VALUE.MAPPING <- constraint_value_columns
    if (!all(active.constraints %in% names(CONSTRAINTS.TO.VALUE.MAPPING))) {
        msg <- paste(active.constraints[!active.constraints %in% names(CONSTRAINTS.TO.VALUE.MAPPING)], collapse = ",")
        stop("active.constraints: incorrect values. The following ",
            "constraints were not available: ", msg)
    }
    check.active <- vapply(active.constraints, function(x) any(!CONSTRAINTS.TO.VALUE.MAPPING[[x]] %in% 
        colnames(constraint.df)), logical(1))
    if (any(check.active)) {
        idx <- which(check.active)
        warning("The primers have no values for: ",
            paste(active.constraints[check.active], collapse = ", "),
            ". Run check_constraints(primers, templates, settings) first.",
            call. = FALSE)
    }
    value.idx <- lapply(CONSTRAINTS.TO.VALUE.MAPPING[active.constraints[!check.active]], function(x) match(x, 
        colnames(constraint.df)))
    return(value.idx)
}
#' Evaluation of Primers for Comparison
#'
#' Evaluate multiple primer sets according to the input constraint settings.
#'
#' @param primer.data List with primer data frames.
#' @param constraint.settings List with constraint.settings.
#' @return List with evaluated primer data frames.
#' @keywords internal
eval_comparison_primers <- function(primer.data, constraint.settings) {
    
    active.constraints <- names(constraint.settings)
    new.data <- primer.data
    for (i in seq_along(primer.data)) {
        constraint.df <- primer.data[[i]]
        mode.directionality <- get_analysis_mode(constraint.df)
        eval.df <- eval_constraints(constraint.df, constraint.settings, active.constraints, 
            mode.directionality, constraint.df)
        primer.df <- update.constraint.values(constraint.df, eval.df)
        new.data[[i]] <- primer.df
    }
    return(new.data)
}
#' Evaluation of Constraints'
#' 
#' Evaluates whether the given primer data frame fulfills the required conditions.
#'
#' Constraint values should be contained in \code{constraint.df}. 
#' For each constraint in \code{active.constraints}, a boolean column with the name
#' \code{EVAL_<constraint_name>} is generated, which indicates whether 
#' a primer in a given rows fulfills a constraint or not.
#'
#' @param constraint.df Primer data frame with computed constraints.
#' @param constraint.settings List with allowed values pers constraint.
#' @param active.constraints Names of constraints to be evaluated.
#' @param mode.directionality Directionality of primers
#' @param primer.df Primer data frame corresponding to \code{constraint.df}.
#' @return Augments the \code{constraint.df} data frame with evaluation columns.
#' @keywords internal
eval_constraints <- function(constraint.df, constraint.settings, active.constraints, 
    mode.directionality = c("fw", "rev", "both"), primer.df) {
    # evaluates constraints, i.e. determines whether constraints are fulfilled or
    # not. Requires that constraints have been precomputed.  Returns a data frame
    # with EVAL_<constraint_name> column, indicating whether the constraints of
    # individual primers (rows) are fulfilled or not.
   
    if (length(mode.directionality) == 0) {
        stop("Please supply the 'mode.directionality' argument.")
    }
    mode.directionality <- match.arg(mode.directionality)
    # exclude constraints that shouldn't be checked
    template.constraints <- c("annealing_DeltaG", "stop_codon", "substitution", "terminal_mismatch_pos", "hexamer_coverage")
    active.constraints <- active.constraints[!active.constraints %in% template.constraints]
    if (length(active.constraints) == 0) {
        return(NULL)
    }
    # use the global variable constraints.to.value.mapping to identify the value
    # columns corresponding to the constraints:
    value.idx <- get_constraint_value_idx(active.constraints, constraint.df)  # idx of constraint values in constraint.df
    # determine if we should constrain both fw and rev, or only one direction
    fw.idx <- which(primer.df$Forward != "")
    rev.idx <- which(primer.df$Reverse != "")
    # one entry per constraint that has values; named by the constraint
    all.constraints <- vector("list", length(value.idx))
    names(all.constraints) <- paste("EVAL_", names(value.idx), sep = "")
    for (i in seq_along(value.idx)) {
        active.constraint <- names(value.idx)[i]
        #message(paste("evaluating constraint: ", active.constraint, sep = ""))
        constraint.idx <- value.idx[[i]]
        constraints <- constraint.settings[[active.constraint]]
        if (any(is.null(names(constraints)) | !names(constraints) %in% c("min", "max"))) {
            msg <- paste("Constraint did not have a proper annotation of min/max setting: ", active.constraint, sep = "")
            stop(msg)
        }
        min.condition <- unname(constraints["min"])
        max.condition <- unname(constraints["max"])
        if (is.na(min.condition)) {
            min.condition <- NULL
        } else if (is.na(max.condition)) {
            max.condition <- NULL
        }
        if (length(constraint.idx) == 2) {
            # fw and rev values are available for current constraint
            eval <- apply_constraint(constraint.df[, constraint.idx[1]], constraint.df[, 
                constraint.idx[2]], min.condition, max.condition, fw.idx, rev.idx, 
                mode.directionality)
        } else {
            eval <- apply_constraint(constraint.df[, constraint.idx[1]], constraint.df[, 
                constraint.idx[1]], min.condition, max.condition, fw.idx, rev.idx, 
                mode.directionality)
        }
        all.constraints[[i]] <- eval
    }
    if (mode.directionality == "both") {
        all.constraints <- lapply(all.constraints, function(y) apply(y, 1, function(x) all(x, 
            na.rm = TRUE)))
    } else if (mode.directionality == "fw") {
        # message(all.constraints)
        all.constraints <- lapply(all.constraints, function(y) y[, "Forward"])
    } else {
        all.constraints <- lapply(all.constraints, function(y) y[, "Reverse"])
    }
    constraint.df <- do.call(cbind, all.constraints)
    return(constraint.df)
}


# The columns of version 1 that hold the binding sites of each primer as
# comma-separated strings; the evaluation holds the same as a table.
site_column_pattern <- paste0("^Basic_|^Off_|^Relative_|^Binding_Position_|",
    "^Binding_Region_Allowed|^Nbr_of_mismatches|^Mismatch_pos|^Covered_Seqs$|",
    "^annealing_DeltaG$|^T_EVAL_|^T_off_EVAL_|^terminal_mismatch_pos$")

# Removes the site columns unless the set is too large for an evaluation.
drop_site_columns <- function(primers, max.sites = 2.5e5) {
    counted <- c("primer_coverage", "Off_primer_coverage")
    sites <- sum(unlist(lapply(intersect(counted, colnames(primers)),
        function(column) as.numeric(primers[[column]]))), na.rm = TRUE)
    if (sites > max.sites) {
        return(primers)
    }
    gone <- grep(site_column_pattern, colnames(primers), value = TRUE)
    for (column in gone) {
        primers[[column]] <- NULL
    }
    primers
}
