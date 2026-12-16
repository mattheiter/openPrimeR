# The evaluation of a primer set: linked tables with accessors (ticket E9-17).

# the constraints that are judged per binding event or template, not per
# primer: their values are in the events and template tables
event_constraints <- c("primer_coverage", "annealing_DeltaG", "stop_codon",
    "substitution", "terminal_mismatch_pos")

#' Constraint Values of Primers as a Table
#'
#' @param primer.df An evaluated primer data frame (see
#' \code{check_constraints}).
#' @param settings A \code{DesignSettings} object with the limits.
#' @return A data frame with one row per primer and constraint value:
#' \code{primer}, \code{constraint}, \code{direction} (\code{fw}, \code{rev},
#' or \code{NA} for properties of the pair or the set), \code{value},
#' \code{min}, \code{max} and \code{passed}.
#' @keywords internal
constraint_table <- function(primer.df, settings) {
    limits <- constraints(settings)
    rows <- list()
    for (name in setdiff(names(limits), event_constraints)) {
        columns <- constraint_value_columns[[name]]
        columns <- columns[columns %in% colnames(primer.df)]
        passed <- primer.df[[paste0("EVAL_", name)]]
        if (is.null(passed)) {
            passed <- rep.int(NA, nrow(primer.df))
        }
        bounds <- limits[[name]]
        lower <- if ("min" %in% names(bounds)) bounds[["min"]] else NA_real_
        upper <- if ("max" %in% names(bounds)) bounds[["max"]] else NA_real_
        for (column in columns) {
            direction <- NA_character_
            if (grepl("_fw$", column)) {
                direction <- "fw"
            } else if (grepl("_rev$", column)) {
                direction <- "rev"
            }
            # a primer has no value in a direction it does not have
            has <- rep.int(TRUE, nrow(primer.df))
            fw_ok <- "Forward" %in% colnames(primer.df)
            rev_ok <- "Reverse" %in% colnames(primer.df)
            if (!is.na(direction) && direction == "fw" && fw_ok) {
                has <- primer.df$Forward != ""
            } else if (!is.na(direction) && direction == "rev" && rev_ok) {
                has <- primer.df$Reverse != ""
            }
            rows[[length(rows) + 1]] <- data.frame(primer = primer.df$ID,
                constraint = name, direction = direction,
                value = as_number(primer.df[[column]]),
                min = lower, max = upper,
                passed = as.logical(passed),
                stringsAsFactors = FALSE)[has, , drop = FALSE]
        }
    }
    if (length(rows) == 0) {
        empty <- data.frame(primer = character(), constraint = character(),
            direction = character(), stringsAsFactors = FALSE)
        empty[c("value", "min", "max")] <- list(numeric(), numeric(), numeric())
        empty$passed <- logical()
        return(empty)
    }
    table <- do.call(rbind, rows)
    rownames(table) <- NULL
    if (has_partners(primer.df)) {
        table$partner <- as.character(table$primer) %in%
            as.character(primer.df$ID)[is_partner(primer.df)]
    }
    table
}

# The columns of a checked primer table that are not part of the result: the
# flags of the constraints (constraint_values() has them), the thermodynamics
# behind the melting temperatures and the strings of the dimers (dimers table of
# the evaluation). The evaluation keeps them.
internal_column_pattern <- paste0("^EVAL_|^DeltaH_|^DeltaS_|^Tm_[CK]_|",
    "^(Self|Cross)_Dimer_(Structure|Idx1|Idx2)$")

# The table without the internal columns; `keep = TRUE` (the deprecated
# argument `v1.columns`) leaves it as it is.
strip_internal_columns <- function(primers, keep = FALSE) {
    if (isTRUE(keep)) {
        return(primers)
    }
    for (column in grep(internal_column_pattern, colnames(primers),
            value = TRUE)) {
        primers[[column]] <- NULL
    }
    primers
}

# The internal columns of primers: from the table where it has them, else from
# the table that the evaluation kept, matched by ID (NA for primers it does not
# know). NULL without a source or any such column.
internal_columns <- function(primers, pattern = internal_column_pattern) {
    own <- grep(pattern, colnames(primers), value = TRUE)
    state <- evaluation_state(primers)
    kept <- character()
    if (!is.null(state)) {
        kept <- grep(pattern, colnames(state$primers), value = TRUE)
    }
    out <- NULL
    for (column in union(own, kept)) {
        value <- primers[[column]]
        if (!column %in% own) {
            at <- match(as.character(primers$ID),
                as.character(state$primers$ID))
            value <- state$primers[[column]][at]
        }
        out <- if (is.null(out)) {
            stats::setNames(data.frame(value), column)
        } else {
            out[[column]] <- value
            out
        }
    }
    out
}

# The flags of the constraints of primers (`EVAL_<constraint>` columns), from
# the table or the evaluation; NULL without any.
eval_flags <- function(primers) {
    internal_columns(primers, "^EVAL_")
}

# The primers with the flags of their constraints as columns, for the readers
# that work on them.
with_eval_flags <- function(primers) {
    found <- eval_flags(primers)
    for (column in setdiff(colnames(found), colnames(primers))) {
        primers[[column]] <- found[[column]]
    }
    primers
}

# Puts the internal columns of the kept tables back into `df` (rows by ID) so
# that the evaluation of a part or a combination has them.
restore_internal_columns <- function(df, parts) {
    for (part in parts) {
        found <- internal_columns(part)
        if (is.null(found)) {
            next
        }
        at <- match(as.character(df$ID), as.character(part$ID))
        for (column in setdiff(colnames(found), colnames(df))) {
            df[[column]] <- found[[column]][at]
        }
        fill <- intersect(colnames(found), colnames(df))
        for (column in fill) {
            missing <- is.na(df[[column]]) & !is.na(at)
            df[[column]][missing] <- found[[column]][at[missing]]
        }
    }
    df
}

# What check_constraints attaches: the inputs of the evaluation, in an
# environment, so that the tables are computed on first use (they need the
# energies of all binding sites, which a plain check does not) and once.
lazy_evaluation <- function(primer.df, template.df, settings) {
    attr(primer.df, "evaluation") <- NULL
    attr(primer.df, "score") <- NULL
    state <- new.env(parent = emptyenv())
    state$primers <- primer.df
    state$templates <- template.df
    state$settings <- settings
    state$value <- NULL
    state
}

# The environment that holds the inputs of an evaluation, or NULL.
evaluation_state <- function(x) {
    state <- attr(x, "evaluation")
    if (is.environment(state)) state else NULL
}

# Whether the primers still are those that the evaluation was made for
# (sequences changed in place make it stale).
primers_match <- function(primers, state) {
    kept <- state$primers
    same <- function(column) {
        identical(as.character(primers[[column]]), as.character(kept[[column]]))
    }
    all(vapply(c("ID", "Forward", "Reverse"), same, logical(1))) &&
        identical(is_partner(primers), is_partner(kept))
}

# The evaluation of a part of an evaluated set, or of a combination of
# evaluated sets: the same templates and settings, evaluated on first use for
# the primers of the result. Nothing is computed here. Parts without an
# evaluation, or evaluated on other templates or settings, give none.
carry_evaluation <- function(df, parts) {
    states <- lapply(parts, evaluation_state)
    if (length(states) == 0 || any(vapply(states, is.null, logical(1)))) {
        return(df)
    }
    first <- states[[1]]
    same <- vapply(states, function(state) {
        identical(state$templates$ID, first$templates$ID) &&
            identical(state$settings, first$settings)
    }, logical(1))
    needed <- c("ID", "Forward", "Reverse")
    if (!all(same) || nrow(df) == 0 || !all(needed %in% names(df)) ||
            anyDuplicated(as.character(df$ID)) > 0) {
        return(df)
    }
    full <- restore_internal_columns(df, parts)
    attr(df, "evaluation") <- lazy_evaluation(full, first$templates,
        first$settings)
    df
}

# The most stable dimers of the primers: one row per primer and type (`self`
# or `cross`) with the free energy, the structure as text and the indices of
# the two variants (self) or primers (cross).
dimer_table <- function(primer.df) {
    one <- function(type, prefix) {
        energy <- primer.df[[paste0(prefix, "_DeltaG")]]
        if (is.null(energy)) {
            return(NULL)
        }
        pick <- function(name) {
            value <- primer.df[[paste0(prefix, "_", name)]]
            if (is.null(value)) rep(NA, nrow(primer.df)) else value
        }
        data.frame(primer = as.character(primer.df$ID), type = type,
            delta_g = as.numeric(energy),
            structure = as.character(pick("Structure")),
            idx1 = as_count(pick("Idx1")),
            idx2 = as_count(pick("Idx2")),
            stringsAsFactors = FALSE)
    }
    table <- rbind(one("self", "Self_Dimer"), one("cross", "Cross_Dimer"))
    if (is.null(table)) {
        table <- data.frame(primer = character(), type = character(),
            delta_g = numeric(), structure = character(), idx1 = integer(),
            idx2 = integer(), stringsAsFactors = FALSE)
    }
    rownames(table) <- NULL
    table
}

# the evaluation of a primer set that went through check_constraints
build_evaluation <- function(primer.df, template.df, settings) {
    tables <- result_tables(primer.df, template.df, settings)
    tables$primers$passed <- NA
    if ("constraints_passed" %in% colnames(primer.df)) {
        row <- match(as.character(tables$primers$primer),
            as.character(primer.df$ID))
        tables$primers$passed <- as.logical(primer.df$constraints_passed)[row]
    }
    parts <- list(events = tables$events, templates = tables$templates,
        primers = tables$primers,
        constraints = constraint_table(primer.df, settings),
        dimers = dimer_table(primer.df),
        set = tables$set, settings = settings)
    structure(parts, class = "Evaluation")
}

#' Evaluate a Primer Set
#'
#' Computes the properties of the primers, checks them against the constraints
#' of the settings, determines which templates the primers cover, and returns
#' the result as linked tables. \code{check_constraints} does the same and
#' attaches the result to the primers it returns; the tables are computed when
#' they are first read, because the energies of all binding sites take longer
#' than the check itself.
#'
#' @param primer.df A \code{Primers} object.
#' @param template.df A \code{Templates} object.
#' @param settings A \code{DesignSettings} object.
#' @param ... Further arguments of \code{\link{check_constraints}}.
#' @param check What to do about findings of \code{\link{check_templates}}:
#' \code{"warn"} (default; the option \code{openPrimeR.check} sets it),
#' \code{"error"} or \code{"none"}.
#' @return An \code{Evaluation}: a list of the tables \code{events},
#' \code{templates}, \code{primers}, \code{constraints}, \code{set} and the
#' \code{settings} used. See \code{\link{evaluation}} for the tables.
#' @seealso \code{\link{evaluation}}
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' ev <- evaluate_set(primer.df[1:3, ], template.df, settings)
#' set_summary(ev)$coverage
evaluate_set <- function(primer.df, template.df = NULL, settings = NULL, ...,
    check = getOption("openPrimeR.check", "warn")) {
    given <- unpack_design(primer.df, template.df, settings)
    primer.df <- given$primers
    template.df <- given$templates
    settings <- use_settings(given$settings)
    if (is(template.df, "Templates")) {
        # only the directions of the primers: no findings on the other ends
        mode <- get_analysis_mode(primer.df)
        found <- run_template_checks(template.df,
            if (is.null(mode)) "both" else mode, check)
        if (any(found$severity == "warning" & found$check == "frame")) {
            # the check said it: the evaluation does not say it again
            old <- options(openPrimeR.frames_reported = TRUE)
            on.exit(options(old), add = TRUE)
        }
    }
    evaluation(check_constraints(primer.df, template.df, settings, ...))
}

#' The Evaluation of a Primer Set
#'
#' The tables of an evaluation, linked by the IDs of primers and templates:
#' \describe{
#' \item{\code{binding_events}}{One row per site where a primer can bind a
#' template: \code{primer}, \code{template}, \code{direction}, \code{start},
#' \code{end}, \code{mismatches}, \code{free_energy}, \code{status}
#' (\code{binds}, \code{rejected} or \code{off target}) and \code{reason}.}
#' \item{\code{template_coverage}}{One row per template: \code{covered},
#' \code{n_primers}, the \code{primers} that cover it, \code{amplicon_length}
#' the \code{reason} why it is not covered, \code{bound}, the share of its
#' binding site that is bound at the annealing temperature (that of
#' \code{\link{design_summary}}; the best primer of the template, with forward
#' and reverse primers the weaker direction; 0 to 1, \code{NA} if it is not
#' covered or \code{min_bound} is 0), and its class \code{binding}:
#' \code{strong} at 90\% or more, \code{medium} from 50\%, and \code{weak}
#' below, which a covered template hardly ever is.}
#' \item{\code{primer_coverage}}{One row per primer: \code{n_covered} (the
#' templates it helps to amplify; with primers of both directions this needs a
#' primer of the other direction giving an amplicon of an allowed length, and
#' binding alone is in \code{binding_events}; partner primers, see
#' \code{\link{read_primers}}, are not listed), \code{n_unique} (the templates that the set loses
#' without the primer), \code{coverage} (ratio from 0 to 1),
#' \code{n_off_target},
#' \code{mean_mismatches} and whether the primer \code{passed} all constraints.}
#' \item{\code{constraint_values}}{One row per primer and property:
#' \code{value}, the limits \code{min} and \code{max} and whether it
#' \code{passed}.}
#' \item{\code{dimers}}{(Read with \code{evaluation(x)$dimers}.) One row per
#' primer and type (\code{self}, \code{cross}): \code{delta_g},
#' \code{structure} and the indices \code{idx1}, \code{idx2}.}
#' \item{\code{set_summary}}{A list for the whole set: \code{coverage},
#' \code{by_group}, \code{uncovered} (the number of templates by reason) and
#' the \code{rules} applied.}
#' }
#' Ratios are between 0 and 1, counts start with \code{n_}, and a missing value
#' means that it was not computed.
#'
#' @param x An \code{Evaluation} from \code{\link{evaluate_set}}, or primers
#' returned by \code{\link{check_constraints}}.
#' @return \code{evaluation} returns the \code{Evaluation}; the other
#' functions return the table they are named for.
#' @name evaluation
#' @aliases binding_events template_coverage primer_coverage constraint_values
#' set_summary uncovered
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' ev <- evaluate_set(primer.df[1:3, ], template.df, settings)
#' head(template_coverage(ev))
#' head(primer_coverage(evaluation(ev)))
evaluation <- function(x) {
    if (inherits(x, "Evaluation")) {
        return(x)
    }
    found <- attr(x, "evaluation")
    if (is.environment(found)) {
        if (!primers_match(x, found)) {
            stop("The primers changed after they were evaluated. Run ",
                "evaluate_set() or check_constraints() again.", call. = FALSE)
        }
        if (is.null(found$value)) {
            found$value <- build_evaluation(found$primers, found$templates,
                found$settings)
        }
        found <- found$value
    }
    if (is.null(found)) {
        stop("No evaluation is attached. Run evaluate_set() or ",
            "check_constraints() on the primers; subsetting or combining ",
            "primers removes it.", call. = FALSE)
    }
    found
}

#' @rdname evaluation
#' @export
binding_events <- function(x) {
    result_table(evaluation(x)$events, "Binding events")
}

#' @rdname evaluation
#' @export
template_coverage <- function(x) {
    result_table(evaluation(x)$templates, "Template coverage")
}

#' @rdname evaluation
#' @export
primer_coverage <- function(x) {
    table <- evaluation(x)$primers
    names(table)[names(table) == "covered"] <- "n_covered"
    names(table)[names(table) == "unique"] <- "n_unique"
    names(table)[names(table) == "off_target"] <- "n_off_target"
    result_table(table, "Primer coverage")
}

#' @rdname evaluation
#' @export
constraint_values <- function(x) {
    result_table(evaluation(x)$constraints, "Constraint values")
}

#' @rdname evaluation
#' @export
set_summary <- function(x) {
    set <- evaluation(x)$set
    class(set) <- c("SetSummary", "list")
    set
}

#' @rdname evaluation
#' @export
uncovered <- function(x) {
    table <- evaluation(x)$templates
    columns <- c("template", "group", "reason")
    result_table(table[!table$covered, columns, drop = FALSE],
        "Templates not covered")
}

#' Coverage as Text
#'
#' @param n Number of covered templates.
#' @param total Number of templates.
#' @return Text such as \code{"24 of 25 (96\%)"}.
#' @keywords internal
format_coverage <- function(n, total) {
    paste0(n, " of ", total, " (", round(100 * n / total, 2), "%)")
}

#' @export
print.Evaluation <- function(x, ...) {
    failed <- failed_primer_count(x$constraints)
    cat(paste0(evaluation_header(x$set, failed, x$constraints), "\n"),
        sep = "")
    cat("Tables: binding_events(), template_coverage(), primer_coverage(), ",
        "constraint_values(), set_summary()\n", sep = "")
    invisible(x)
}

#' @rdname evaluation
#' @param object An \code{Evaluation}.
#' @param ... Not used.
#' @method summary Evaluation
#' @export
summary.Evaluation <- function(object, ...) {
    object$set
}

# The coverage statistics by template group from the tables of an evaluation:
# the columns that get_cvg_stats reports, without the text columns.
cvg_stats_from_tables <- function(ev, total.percentages = FALSE) {
    templates <- ev$templates
    primers <- ev$primers
    n_all <- nrow(templates)
    with_fw <- primers$primer[primers$direction %in% c("fw", "both")]
    with_rev <- primers$primer[primers$direction %in% c("rev", "both")]
    covering <- templates$primers
    in_group <- function(idx, keep = NULL) {
        ids <- unique(unlist(covering[idx]))
        if (!is.null(keep)) {
            ids <- ids[ids %in% keep]
        }
        length(ids)
    }
    covered_by <- function(idx, keep) {
        sum(vapply(covering[idx], function(x) any(x %in% keep), logical(1)))
    }
    one <- function(idx, group, total_n) {
        n <- length(idx)
        n_cov <- sum(templates$covered[idx])
        n_fw <- covered_by(idx, with_fw)
        n_rev <- covered_by(idx, with_rev)
        data.frame(Group = group, N = n, N_primer = in_group(idx),
            primer_coverage = n_cov, Coverage_Ratio = n_cov / total_n,
            N_primer_fw = in_group(idx, with_fw), primer_coverage_fw = n_fw,
            Coverage_Ratio_fw = n_fw / total_n,
            N_primer_rev = in_group(idx, with_rev), primer_coverage_rev = n_rev,
            Coverage_Ratio_rev = n_rev / total_n, stringsAsFactors = FALSE)
    }
    groups <- sort(unique(templates$group))
    by_group <- lapply(groups, function(g) {
        idx <- which(templates$group == g)
        one(idx, g, if (total.percentages) n_all else length(idx))
    })
    if (total.percentages) {
        by_group <- lapply(by_group, function(x) {
            x$N <- n_all
            x
        })
    }
    total <- one(seq_len(n_all), "Total", n_all)
    total$N_primer <- nrow(primers)
    total$N_primer_fw <- length(with_fw)
    total$N_primer_rev <- length(with_rev)
    out <- do.call(rbind, c(list(total), by_group))
    out$Coverage <- format_coverage(out$primer_coverage, out$N)
    out$Coverage_fw <- format_coverage(out$primer_coverage_fw, out$N)
    out$Coverage_rev <- format_coverage(out$primer_coverage_rev, out$N)
    out
}

# The evaluation attached to primers, or NULL if there is none or if it is too
# large to hold: the binding sites of a big set with many mismatches do not fit
# into a table. Then the columns of the primers are the source.
evaluation_if_possible <- function(primers) {
    state <- attr(primers, "evaluation")
    if (is.null(state)) {
        return(NULL)
    }
    if (is.environment(state)) {
        if (isTRUE(state$too_large) || !primers_match(primers, state)) {
            return(NULL)
        }
    }
    tryCatch(evaluation(primers),
        "openprimer::ResultTooLarge" = function(e) {
            if (is.environment(state)) {
                state$too_large <- TRUE
            }
            NULL
        })
}

# The tables of an evaluation if only sites with at most this many mismatches
# bind: the coverage at fewer mismatches than the settings allow.
evaluation_at <- function(primers, max.mismatches) {
    state <- attr(primers, "evaluation")
    ev <- evaluation_if_possible(primers)
    if (is.null(ev) || !is.environment(state)) {
        return(NULL)
    }
    events <- ev$events
    too_many <- events$status == "binds" & events$mismatches > max.mismatches
    events$status[too_many] <- "rejected"
    events$reason[too_many] <- "more mismatches than allowed"
    tables <- result_tables(state$primers, state$templates, state$settings,
        events = events)
    tables$constraints <- ev$constraints
    structure(tables, class = "Evaluation")
}

# The binding sites that the mismatch plots and statistics are drawn from, in
# the layout of the old mismatch table: one row per primer, template and
# direction and kind of coverage. The best site (fewest mismatches) is used.
# Only the sites that bind under all rules ("constrained"). NULL without an
# evaluation.
mismatch_sites <- function(primers, templates) {
    events <- site_events(primers, templates)
    if (is.null(events)) {
        return(NULL)
    }
    events <- events[events$on_target & events$template %in% templates$ID, ,
        drop = FALSE]
    events <- events[order(events$mismatches), , drop = FALSE]
    needed <- ifelse(primers$Direction == "both", 2L, 1L)
    names(needed) <- as.character(primers$ID)
    one <- function(x, type) {
        x <- x[!duplicated(x[c("primer", "template", "direction")]), ]
        # a pair covers a template only if both of its primers bind
        pair <- paste(x$primer, x$template)
        found <- table(pair)[pair]
        x <- x[found == needed[as.character(x$primer)], , drop = FALSE]
        data.frame(Primer = as.character(x$primer), Direction = x$direction,
            Template = x$template,
            Group = templates$Group[match(x$template, templates$ID)],
            Position_3prime = x$mismatch_3prime,
            Position_3terminus = x$mismatch_3prime,
            Number_of_mismatches = x$mismatches,
            Start = x$start, End = x$end,
            Coverage_Type = rep.int(type, nrow(x)),
            stringsAsFactors = FALSE)
    }
    binding <- events[events$status == "binds", , drop = FALSE]
    out <- one(binding, "constrained")
    out$Primer <- factor(out$Primer, levels(primers$ID))
    out$Coverage_Type <- factor(out$Coverage_Type, levels = "constrained")
    out
}

# The binding positions of the sites that cover templates, relative to the
# allowed region of the template: from its end for forward primers ("fw"), from
# its start for reverse primers ("rev"). One row per site, forward sites first.
binding_regions_from_sites <- function(sites, primers, templates, direction,
    relation, coordinates = c("region", "template")) {
    coordinates <- match.arg(coordinates)
    sites <- sites[sites$Coverage_Type == "constrained", , drop = FALSE]
    sites <- sites[sites$Template %in% templates$ID, , drop = FALSE]
    wanted <- if (direction == "both") c("fw", "rev") else direction
    sites <- sites[sites$Direction %in% wanted, , drop = FALSE]
    row <- match(sites$Template, templates$ID)
    if (coordinates == "template") {
        # positions of the template as given, counted from the 5' end (the
        # 3' end for the reverse relation), starting at 1
        width <- nchar(as.character(templates$Sequence))[row]
        if (relation == "fw") {
            start <- sites$Start
            finish <- sites$End
        } else {
            start <- width - sites$End + 1L
            finish <- width - sites$Start + 1L
        }
    } else if (relation == "fw") {
        end <- as.integer(templates$Allowed_End_fw)[row]
        start <- sites$Start - end - 1L
        finish <- sites$End - end - 1L
    } else {
        begin <- as.integer(templates$Allowed_Start_rev)[row]
        start <- begin - sites$End - 1L
        finish <- begin - sites$Start - 1L
    }
    shown <- match(as.character(sites$Primer), as.character(primers$ID))
    first <- order(match(sites$Direction, wanted), shown, row)
    if (length(first) == 0) {
        return(NULL)
    }
    out <- data.frame(ID = primers$ID[shown][first],
        Direction = as.character(primers$Direction)[shown][first],
        Start = start[first], End = finish[first], stringsAsFactors = FALSE)
    if (relation == "rev") {
        # the columns keep their places, the names are swapped
        out <- out[, c("ID", "Direction", "End", "Start")]
        colnames(out) <- c("ID", "Direction", "End", "Start")
    }
    out
}

# The data of the primer plot from the sites that cover templates: one row for
# every template, followed by one row for every primer that covers it, and the
# positions of the sites relative to the allowed region, as for
# \code{binding_regions_from_sites}.
plot_primer_data_from_sites <- function(sites, primers, templates, relation) {
    chosen <- sites$Coverage_Type == "constrained" &
        sites$Primer %in% primers$ID
    sites <- sites[chosen, , drop = FALSE]
    n <- nrow(templates)
    row <- match(sites$Template, templates$ID)
    primer.row <- match(as.character(sites$Primer), as.character(primers$ID))
    if (relation == "fw") {
        end <- as.integer(templates$Allowed_End_fw)[row]
        low <- sites$Start - end - 1L
        high <- sites$End - end - 1L
    } else {
        begin <- as.integer(templates$Allowed_Start_rev)[row]
        low <- begin - sites$Start - 1L
        high <- begin - sites$End - 1L
    }
    is.fw <- sites$Direction == "fw"
    # a primer covers a template with the sites of its directions
    pairs <- unique(data.frame(template = row, primer = primer.row))
    pairs <- pairs[order(pairs$template, pairs$primer), , drop = FALSE]
    key <- paste(pairs$template, pairs$primer)
    at <- function(direction, values) {
        found <- sites$Direction == direction
        values[found][match(key, paste(row, primer.row)[found])]
    }
    p.fw <- primers$Forward != ""
    p.rev <- primers$Reverse != ""
    # templates are covered by a pair if a forward and a reverse primer bind
    mode <- get_analysis_mode(primers)
    n.fw <- tabulate(pairs$template[p.fw[pairs$primer]], n)
    n.rev <- tabulate(pairs$template[p.rev[pairs$primer]], n)
    n.any <- tabulate(pairs$template, n)
    covered <- if (mode == "both") pmin(n.fw, n.rev) != 0 else n.any != 0
    # layout: a row per template, then a row per covering primer
    per.template <- 1L + n.any
    y.template <- c(0L, cumsum(per.template))[seq_len(n)] + 1L
    template.data <- data.frame(ID = as.character(templates$ID), y = y.template,
        Type = ifelse(covered, "Covered Sequence", "Not-covered Sequence"),
        stringsAsFactors = FALSE)
    if (relation == "fw") {
        start <- -as.integer(templates$Allowed_End_fw)
        stop <- nchar(as.character(templates$Sequence)) -
            as.integer(templates$Allowed_End_fw) - 1L
    } else {
        start <- as.integer(templates$Allowed_Start_rev) -
            nchar(as.character(templates$Sequence))
        stop <- nchar(as.character(templates$Sequence)) - start - 1L
    }
    template.data$x_start <- start
    template.data$x_end <- stop
    template.data$x_start_rev <- NA_real_
    template.data$x_end_rev <- NA_real_
    primer.data <- NULL
    if (nrow(pairs) > 0) {
        offset <- ave(seq_len(nrow(pairs)), pairs$template, FUN = seq_along)
        primer.data <- data.frame(ID = as.character(primers$ID)[pairs$primer],
            y = y.template[pairs$template] + offset, Type = "Primer",
            x_start = at("fw", low), x_end = at("fw", high),
            x_start_rev = at("rev", high), x_end_rev = at("rev", low),
            stringsAsFactors = FALSE)
    }
    long <- rbind(template.data, primer.data)
    long <- long[order(long$y), , drop = FALSE]
    primer_plot_table(long)
}

# The templates that each primer covers, as indices into the templates (NA for
# a template that is not in `template.df`). Where the primers carry the column
# of version 1 with the covered templates, that is the source, so that code
# that rewrote the column is respected; without it (and for no template set
# other than the one evaluated) the evaluation is.
covered_indices <- function(primer.df, template.df) {
    if ("Covered_Seqs" %in% colnames(primer.df)) {
        return(covered_seqs_to_idx(primer.df$Covered_Seqs, template.df))
    }
    ev <- evaluation(primer.df)
    known <- as.character(ev$templates$template)
    if (!all(as.character(template.df$ID) %in% known)) {
        stop("The evaluation was made for other templates.", call. = FALSE)
    }
    cover <- evaluation_cover(ev, primer.df, template.df)
    lapply(seq_len(nrow(cover)), function(i) which(cover[i, ]))
}

# Whether the coverage of the primers is known: they carry the column of version
# 1 with the covered templates or an evaluation.
has_coverage <- function(primers) {
    "Covered_Seqs" %in% colnames(primers) ||
        !is.null(evaluation_if_possible(primers))
}

# The binding sites of primers that carry the columns of version 1 but no
# evaluation (saved objects of version 1, `v1.columns = TRUE` after the
# evaluation was lost), as a table of events: the one place that reads the
# comma-separated strings. One site per primer, template and direction, the
# ones that bind; `Off_*` give the off-target sites. NULL without the columns.
legacy_events <- function(primers, templates) {
    if (!"Covered_Seqs" %in% colnames(primers)) {
        return(NULL)
    }
    pieces <- function(x) strsplit(as.character(x), split = ",")[[1]]
    positions_of <- function(x) {
        strsplit(as.character(x), split = ",(?=\\()", perl = TRUE)[[1]]
    }
    one <- function(i, prefix, direction) {
        column <- function(name) primers[[paste0(prefix, name)]][i]
        ids <- pieces(column("Covered_Seqs"))
        if (length(ids) == 0) {
            return(NULL)
        }
        value <- function(name) {
            x <- primers[[paste0(prefix, name, "_", direction)]]
            if (is.null(x)) rep(NA_character_, length(ids)) else pieces(x[i])
        }
        start <- value("Binding_Position_Start")
        if (all(is.na(start)) || length(start) != length(ids)) {
            return(NULL)
        }
        mm_text <- primers[[paste0(prefix, "Mismatch_pos_", direction)]]
        where <- if (is.null(mm_text)) {
            rep("()", length(ids))
        } else {
            positions_of(mm_text[i])
        }
        own <- if (direction == "fw") "Forward" else "Reverse"
        sequence <- primers[[own]][i]
        last <- vapply(where, function(w) {
            digits <- strsplit(gsub("[()]", "", w), ",")[[1]]
            at <- as_number(digits)
            at <- at[!is.na(at)]
            if (length(at) == 0) NA_real_ else nchar(sequence) - max(at) + 1
        }, numeric(1), USE.NAMES = FALSE)
        energy <- primers[["annealing_DeltaG"]]
        free_energy <- rep(NA_real_, length(ids))
        if (!is.null(energy) && prefix == "" &&
                length(pieces(energy[i])) == length(ids)) {
            free_energy <- as.numeric(pieces(energy[i]))
        }
        data.frame(primer = as.character(primers$ID[i]),
            template = as.character(
                templates$ID[match(ids, templates$Identifier)]),
            direction = direction,
            strand = if (direction == "fw") "+" else "-",
            start = as.integer(start),
            end = as.integer(value("Binding_Position_End")),
            mismatches = as.integer(value("Nbr_of_mismatches")),
            mismatch_3prime = last, free_energy = free_energy,
            on_target = prefix == "",
            status = if (prefix == "") "binds" else "off target",
            reason = NA_character_, positions = where,
            stringsAsFactors = FALSE)
    }
    rows <- list()
    for (i in seq_len(nrow(primers))) {
        type <- as.character(primers$Direction[i])
        for (direction in c("fw", "rev")) {
            if (type %in% c(direction, "both")) {
                for (prefix in c("", "Off_")) {
                    rows[[length(rows) + 1]] <- one(i, prefix, direction)
                }
            }
        }
    }
    events <- do.call(rbind, rows)
    if (is.null(events)) {
        return(NULL)
    }
    events <- events[!is.na(events$template), , drop = FALSE]
    rownames(events) <- NULL
    events
}

# The events of an evaluation with those that bind but cover nothing marked as
# rejected: a site counts only if its primer covers the template
evaluation_covered_events <- function(ev) {
    events <- ev$events
    template <- match(events$template, ev$templates$template)
    counts <- logical(nrow(events))
    for (rows in split(seq_len(nrow(events)), template)) {
        covering <- ev$templates$primers[[template[rows[1]]]]
        counts[rows] <- events$primer[rows] %in% covering
    }
    events$status[events$status == "binds" & !counts] <- "rejected"
    events
}

# The binding events of primers for reading: those of their evaluation, else
# (saved objects of version 1) those of their v1 columns. NULL if there is no
# source, or if the templates are not those that were evaluated.
site_events <- function(primers, templates) {
    ev <- evaluation_if_possible(primers)
    if (!is.null(ev)) {
        if (!all(templates$ID %in% ev$templates$template)) {
            return(NULL)
        }
        return(evaluation_covered_events(ev))
    }
    legacy_events(primers, templates)
}
