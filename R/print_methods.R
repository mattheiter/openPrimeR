#' @include primers.R templates.R evaluation.R
NULL

# Readable printing of the objects that users see most (tickets E10-09 to
# E10-11): a header with the numbers that matter, a short table, a limit on the
# rows with a note for the rest. Only show() and print() change; the objects
# stay data frames (or lists) for every other use.

#' The Number of Rows That a Print Shows.
#'
#' @param n The number of rows, or \code{NULL} for the option
#' \code{openPrimeR.print_rows} (default 20).
#' @return A number, \code{Inf} for all rows.
#' @keywords internal
print_limit <- function(n = NULL) {
    if (is.null(n)) {
        n <- getOption("openPrimeR.print_rows", 20L)
    }
    if (!is.numeric(n) || length(n) != 1 || is.na(n) || n < 0) {
        stop("'n' should be a number of rows (Inf for all).", call. = FALSE)
    }
    n
}

# the note for the rows that are not shown, or NULL
rows_note <- function(total, shown, what = "rows", how = "n = Inf") {
    if (total <= shown) {
        return(NULL)
    }
    sprintf("... and %d more %s (print(x, %s) shows all)", total - shown, what,
        how)
}

# prints the first n rows of a table as text, then the note on the others
print_rows <- function(table, n, what = "rows", how = "n = Inf") {
    shown <- min(nrow(table), n)
    if (shown > 0) {
        print.data.frame(table[seq_len(shown), , drop = FALSE], right = FALSE,
            row.names = FALSE)
    }
    note <- rows_note(nrow(table), shown, what, how)
    if (!is.null(note)) {
        cat(note, "\n", sep = "")
    }
    invisible(table)
}

# a vector as text: "a (3), b (2), ... and 4 more", the most frequent first
count_text <- function(x, max = 6L) {
    counts <- sort(table(as.character(x)), decreasing = TRUE)
    ranking <- order(-as.integer(counts), names(counts), method = "radix")
    counts <- counts[ranking]
    shown <- utils::head(counts, max)
    text <- paste0(names(shown), " (", as.integer(shown), ")", collapse = ", ")
    if (length(counts) > max) {
        text <- paste0(text, ", ... and ", length(counts) - max, " more")
    }
    text
}

# the range of numbers as text: "18 to 22", or "20"
range_text <- function(x, unit = "") {
    x <- x[!is.na(x)]
    if (length(x) == 0) {
        return("none")
    }
    r <- range(x)
    if (r[1] == r[2]) {
        paste0(format(r[1], trim = TRUE), unit)
    } else {
        paste0(format(r[1], trim = TRUE), " to ", format(r[2], trim = TRUE),
            unit)
    }
}

# ---- evaluation

# The lines that describe an evaluation: shared by the print of the evaluation,
# of the evaluated primers and of the set summary.
evaluation_header <- function(set, failed_primers = NULL,
    constraints = NULL) {
    covered <- round(set$coverage * set$templates)
    title <- paste0("Evaluation of ", set$primers, " primers on ",
        set$templates, " templates")
    partners <- as.character(set$partners$primer)
    if (length(partners) > 0) {
        title <- paste0("Evaluation of ", set$primers, " primers and ",
            length(partners), " partner ",
            if (length(partners) == 1) "primer" else "primers", " on ",
            set$templates, " templates")
    }
    lines <- c(title,
        paste0("Coverage: ", format_coverage(covered, set$templates)),
        partner_assumption(partners), partner_lines(set),
        if (!is.null(set$tails)) paste0("5' tails: ", set$tails,
            " (counted for dimers and hairpins only)"))
    if (length(set$uncovered) > 0) {
        total <- sum(as.integer(set$uncovered))
        why <- paste0("  ", as.integer(set$uncovered), ": ",
            names(set$uncovered))
        lines <- c(lines, paste0("Not covered: ", total, " templates"), why)
    }
    if (!is.null(failed_primers)) {
        unmet <- paste0("Constraints not met: ", failed_primers, " of ",
            set$primers, " primers")
        often <- most_often_failed(constraints)
        if (nzchar(often)) {
            unmet <- paste0(unmet, " (most often ", often, ")")
        }
        lines <- c(lines, unmet)
    }
    lines
}

# what is to be checked about the partners of a set
partner_lines <- function(set) {
    notes <- c(set$partner_notes, partner_binding_note(set$partners))
    if (length(notes) > 0) {
        paste0("WARNING: ", notes)
    }
}

# the rows of the constraint table that a primer fails; the spread of the
# melting temperatures belongs to the set and is not counted for a primer
failed_rows <- function(constraints) {
    checked <- constraints$passed
    keep <- !is.na(checked) & !checked &
        constraints$constraint != "melting_temp_diff"
    if (!is.null(constraints$partner)) {
        keep <- keep & !constraints$partner
    }
    constraints[keep, , drop = FALSE]
}

# the number of primers that fail at least one constraint
failed_primer_count <- function(constraints) {
    length(unique(failed_rows(constraints)$primer))
}

# the constraints that most primers fail, as "gc_ratio 6, gc_clamp 4"
most_often_failed <- function(constraints, max = 3L) {
    if (is.null(constraints)) {
        return("")
    }
    failed <- failed_rows(constraints)
    if (nrow(failed) == 0) {
        return("")
    }
    per <- tapply(failed$primer, failed$constraint,
        function(x) length(unique(x)))
    per <- per[order(-per, names(per), method = "radix")]
    per <- utils::head(per, max)
    paste0(constraint_label(names(per)), " ", as.integer(per),
        collapse = ", ")
}

# ---- primers

# whether a constraint of a direction (NA: of the set) applies to a primer
applies <- function(constraint_direction, primer_direction) {
    primer_direction == "both" | is.na(constraint_direction) |
        constraint_direction == primer_direction
}

# the value of a constraint for each primer, as text: "20" or "20/21" if the
# forward and reverse primer of a pair differ
constraint_text <- function(constraints, name, ids, directions, digits = 1) {
    rows <- constraints[constraints$constraint == name, , drop = FALSE]
    names(directions) <- ids
    vapply(ids, function(id) {
        keep <- rows$primer == id & applies(rows$direction, directions[[id]])
        value <- rows$value[keep]
        value <- value[!is.na(value)]
        if (length(value) == 0) {
            return("")
        }
        text <- unique(format(round(value, digits), trim = TRUE))
        paste(text, collapse = "/")
    }, "", USE.NAMES = FALSE)
}

# the constraints that a primer does not meet, as text
# the constraints with short names for the table
constraint_label <- function(x) {
    short <- c(primer_length = "length", gc_clamp = "gc_clamp",
        gc_ratio = "gc_ratio", no_runs = "runs", no_repeats = "repeats",
        melting_temp_range = "Tm", melting_temp_diff = "Tm_diff",
        self_dimerization = "self_dimer", cross_dimerization = "cross_dimer",
        secondary_structure = "structure")
    ifelse(x %in% names(short), short[x], x)
}

# a sequence cut to a length
cut_text <- function(x, width = 30L) {
    x <- as.character(x)
    long <- nchar(x) > width
    x[long] <- paste0(substr(x[long], 1L, width - 3L), "...")
    x
}

# the sequence of a primer for the table: forward, reverse or both
primer_sequence <- function(primers) {
    fw <- as.character(primers$Forward)
    rev <- as.character(primers$Reverse)
    out <- ifelse(nzchar(fw), fw, rev)
    both <- nzchar(fw) & nzchar(rev)
    out[both] <- paste(fw[both], rev[both], sep = " / ")
    cut_text(out, 24L)
}

# the direction of a primer: fw, rev or both
primer_direction <- function(primers) {
    fw <- nzchar(as.character(primers$Forward))
    rev <- nzchar(as.character(primers$Reverse))
    ifelse(fw & rev, "both", ifelse(fw, "fw", "rev"))
}

# The table of primers with the evaluation: one row per primer. The direction
# is left out where all primers have the same one.
primer_overview <- function(primers, ev = NULL) {
    table <- primer_overview_all(primers, ev)
    if (length(unique(table$Dir)) == 1) {
        table$Dir <- NULL
    }
    table
}

primer_overview_all <- function(primers, ev = NULL) {
    ids <- as.character(primers$ID)
    table <- data.frame(ID = cut_text(ids, 22L),
        Dir = primer_direction(primers),
        Sequence = primer_sequence(primers),
        stringsAsFactors = FALSE)
    partner <- is_partner(primers)
    if (is.null(ev)) {
        length_fw <- suppressWarnings(as.numeric(primers$primer_length_fw))
        length_rev <- suppressWarnings(as.numeric(primers$primer_length_rev))
        table$Length <- ifelse(!is.na(length_fw) & length_fw > 0,
            as.character(length_fw), as.character(length_rev))
        if ("Degeneracy_fw" %in% colnames(primers)) {
            table$Variants <- as.character(primers$Degeneracy_fw)
        }
        return(table)
    }
    cons <- ev$constraints
    direction <- table$Dir
    table$Length <- constraint_text(cons, "primer_length", ids, direction, 0)
    table$Tm <- constraint_text(cons, "melting_temp_range", ids, direction, 1)
    table$GC <- constraint_text(cons, "gc_ratio", ids, direction, 2)
    covered <- ev$primers$covered[match(ids, ev$primers$primer)]
    table$Covers <- ifelse(is.na(covered), "", as.character(covered))
    table$Covers[partner] <- "partner"
    if ("Degeneracy_fw" %in% colnames(primers)) {
        # the number of sequences that the ambiguous bases stand for
        variants <- ifelse(direction == "rev", primers$Degeneracy_rev,
            primers$Degeneracy_fw)
        table$Variants <- as.character(variants)
    }
    table
}

#' Prints Primers as a Summary.
#'
#' Primers with an evaluation (the result of \code{check_constraints()}) show
#' the numbers of the evaluation and a table with one row per primer: the
#' length, the melting temperature, the GC ratio, the number of templates it
#' covers and the constraints it does not meet. Other primers show a short
#' table of what they have. The data frame is unchanged: use \code{$},
#' \code{[}, \code{head()} or \code{as.data.frame()} for the columns.
#'
#' @param x A \code{Primers} object.
#' @param n The number of primers to show, \code{Inf} for all. Default: the
#' option \code{openPrimeR.print_rows} or 20.
#' @param full Whether to print the whole data frame as in version 1.
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @keywords internal
#' @export
print.Primers <- function(x, n = NULL, full = FALSE, ...) {
    if (isTRUE(full)) {
        my_show_df(asS3(x))
        return(invisible(x))
    }
    n <- print_limit(n)
    if (nrow(x) == 0) {
        cat("Primers: none\n")
        return(invisible(x))
    }
    ev <- evaluation_if_possible(x)
    if (is.null(ev)) {
        cat("Primers: ", nrow(x), " (not evaluated: check_constraints() ",
            "computes coverage and constraints)\n", sep = "")
    } else {
        failed <- failed_primer_count(ev$constraints)
        cat(paste0(evaluation_header(ev$set, failed, ev$constraints), "\n"),
            sep = "")
    }
    cat("\n")
    print_rows(primer_overview(x, ev), n, "primers")
    if (is.null(ev)) {
        cat("\nAll columns: as.data.frame(x); the whole table: ",
            "print(x, full = TRUE)\n", sep = "")
    } else {
        cat("\nTables: constraint_values(x), primer_coverage(x), ",
            "template_coverage(x), set_summary(x); evaluation(x) holds all.\n",
            sep = "")
    }
    invisible(x)
}

setMethod("show", "Primers", function(object) {
    print.Primers(object)
})

# ---- templates

#' Prints Templates as a Summary.
#'
#' Shows how many templates there are, their lengths, the groups, whether and
#' where the binding regions are set, and a table of the first templates. The
#' data frame is unchanged: use \code{$}, \code{[}, \code{head()} or
#' \code{as.data.frame()} for the columns.
#'
#' @param x A \code{Templates} object.
#' @param n The number of templates to show, \code{Inf} for all. Default: the
#' option \code{openPrimeR.print_rows} or 20.
#' @param full Whether to print the whole data frame as in version 1.
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @keywords internal
#' @export
print.Templates <- function(x, n = NULL, full = FALSE, ...) {
    if (isTRUE(full)) {
        my_show_df(asS3(x))
        return(invisible(x))
    }
    n <- print_limit(n)
    if (nrow(x) == 0) {
        cat("Templates: none\n")
        return(invisible(x))
    }
    df <- asS3(x)
    cat("Templates: ", nrow(x), ", ", range_text(df$Sequence_Length), " nt\n",
        sep = "")
    if ("Group" %in% colnames(df)) {
        cat("Groups: ", count_text(df$Group), "\n", sep = "")
    }
    for (direction in c("fw", "rev")) {
        cat(region_summary(df, direction), "\n", sep = "")
    }
    cat("\n")
    print_rows(template_overview(df), n, "templates")
    cat("\nAll columns: as.data.frame(x); the whole table: ",
        "print(x, full = TRUE)\n", sep = "")
    invisible(x)
}

setMethod("show", "Templates", function(object) {
    print.Templates(object)
})

# the binding region of one direction as a line
region_summary <- function(df, direction) {
    label <- if (direction == "fw") "Forward" else "Reverse"
    fix <- "assign_binding_regions() sets it"
    start <- df[[paste0("Allowed_Start_", direction)]]
    end <- df[[paste0("Allowed_End_", direction)]]
    if (is.null(start) || is.null(end)) {
        return(paste0(label, " binding region: not set (", fix, ")"))
    }
    set <- !is.na(start) & !is.na(end) & end >= start
    if (!any(set)) {
        return(paste0(label, " binding region: not set (", fix, ")"))
    }
    text <- paste0(label, " binding region: ", sum(set), " of ", nrow(df),
        " templates, ", range_text((end - start + 1)[set]), " nt")
    expressed <- df[[paste0("Expressed_", direction)]]
    if (!is.null(expressed) && !all(is.na(expressed))) {
        text <- paste0(text, if (all(expressed, na.rm = TRUE)) {
            ", expressed"
        } else if (!any(expressed, na.rm = TRUE)) {
            ", not expressed"
        } else {
            ", expressed for some"
        })
    }
    if (sum(set) < nrow(df)) {
        text <- paste0(text, "; ", nrow(df) - sum(set),
            " without (assign_binding_regions() sets them)")
    }
    text
}

# the table of templates for the print
template_overview <- function(df) {
    region <- function(direction) {
        start <- df[[paste0("Allowed_Start_", direction)]]
        end <- df[[paste0("Allowed_End_", direction)]]
        if (is.null(start) || is.null(end)) {
            return(rep("", nrow(df)))
        }
        ifelse(is.na(start) | is.na(end), "", paste0(start, "-", end))
    }
    data.frame(ID = cut_text(df$ID, 28L),
        Group = if ("Group" %in% colnames(df)) as.character(df$Group) else "",
        Length = df$Sequence_Length, Forward = region("fw"),
        Reverse = region("rev"), stringsAsFactors = FALSE)
}

# ---- tables of results

#' Marks a Table as a Result Table for Printing.
#'
#' The table stays a data frame; the class only changes how it is printed: a
#' header, the first rows and a note for the rest.
#'
#' @param table A data frame.
#' @param what What the table is, for the header.
#' @param after Lines to print after the header.
#' @return \code{table} with the class \code{ResultTable}.
#' @keywords internal
result_table <- function(table, what, after = NULL) {
    attr(table, "what") <- what
    attr(table, "after") <- after
    class(table) <- c("ResultTable", setdiff(class(table), "ResultTable"))
    table
}

#' Prints a Result Table.
#'
#' @param x A \code{ResultTable}.
#' @param n The number of rows to show, \code{Inf} for all. Default: the
#' option \code{openPrimeR.print_rows} or 20.
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @keywords internal
#' @export
print.ResultTable <- function(x, n = NULL, ...) {
    n <- print_limit(n)
    what <- attr(x, "what")
    if (is.null(what)) {
        what <- "Table"
    }
    cat(what, ": ", nrow(x), " rows, ", ncol(x), " columns\n", sep = "")
    after <- attr(x, "after")
    if (length(after) > 0) {
        cat(paste0(after, "\n"), sep = "")
    }
    if (nrow(x) == 0) {
        return(invisible(x))
    }
    plain <- x
    class(plain) <- setdiff(class(plain), "ResultTable")
    attr(plain, "what") <- NULL
    attr(plain, "after") <- NULL
    print_rows(plain, n)
    invisible(x)
}

# ---- the summary of a set

#' Prints the Summary of a Set.
#'
#' @param x The result of \code{set_summary()}.
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @keywords internal
#' @export
print.SetSummary <- function(x, ...) {
    cat(paste0(evaluation_header(x), "\n"), sep = "")
    if (is.data.frame(x$by_group) && nrow(x$by_group) > 0) {
        cat("\nBy group:\n")
        by_group <- x$by_group
        if ("coverage" %in% colnames(by_group)) {
            by_group$coverage <- paste0(round(100 * by_group$coverage, 1), "%")
        }
        print.data.frame(by_group, right = FALSE, row.names = FALSE)
    }
    cat("\nAll entries: names(x), for example x$by_group and x$uncovered.\n")
    invisible(x)
}

# ---- the sets of subset_primer_set()

#' Prints the Subsets of a Primer Set.
#'
#' One line per subset: the size, the coverage if known and the primers.
#'
#' @param x The result of \code{subset_primer_set()}.
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @keywords internal
#' @export
print.PrimerSubsets <- function(x, ...) {
    cat(length(x), " subsets of a primer set\n", sep = "")
    for (i in seq_along(x)) {
        subset <- x[[i]]
        coverage <- attr(subset, "coverage")
        text <- if (is.null(coverage)) "" else
            paste0(", coverage ", round(100 * coverage, 1), "%")
        exact <- if (isTRUE(attr(subset, "exact"))) "" else " (best found)"
        ids <- cut_text(paste(as.character(subset$ID), collapse = ", "), 60L)
        line <- sprintf("[[%d]] %d primers%s%s: %s", i, nrow(subset), text,
            exact, ids)
        cat(line, "\n", sep = "")
    }
    cat("The primers of one subset: x[[i]]\n")
    invisible(x)
}

# ---- design results

#' Prints the Result of a Primer Design.
#'
#' Shows the designed primers, then the lines of \code{\link{design_summary}},
#' then where the rest is. The result stays a list: use \code{$opti} for the
#' primers, \code{$report} for the report, \code{$score} and so on.
#'
#' @param x The result of \code{\link{design_primers}}.
#' @param n The number of primers to show, \code{Inf} for all. Default: the
#' option \code{openPrimeR.print_rows} or 20.
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @keywords internal
#' @export
print.DesignResult <- function(x, n = NULL, ...) {
    n <- print_limit(n)
    primers <- x$opti
    count <- if (is.null(primers)) 0L else nrow(primers)
    if (count == 0) {
        cat("Primer design: no primers were selected.\n")
        cat("\nNo primer met the constraints for any template. ",
            "design_summary(x) says why;\n", "x$input_checks has the findings ",
            "on the templates, x$report the details.\n", sep = "")
        return(invisible(x))
    }
    kinds <- c("fw", "rev", "both")
    direction <- table(factor(primer_direction(primers), levels = kinds))
    parts <- paste(direction[direction > 0], names(direction)[direction > 0])
    cat("Primer design: ", count, if (count == 1) " primer" else " primers",
        " (", paste(parts, collapse = ", "), ")\n\n", sep = "")
    # the melting temperatures say whether the primers match one another
    print_rows(primer_overview(primers, evaluation_if_possible(primers)), n,
        "primers")
    lines <- tryCatch(design_summary(x, quiet = TRUE),
        error = function(e) character(0))
    if (length(lines) > 0) {
        cat("\n", paste0(lines, "\n"), sep = "")
    }
    cat("\nThe primers: x$opti; write_primers(x, \"primers.csv\") stores ",
        "them, write_primers(x, \"order.csv\", compact = TRUE) writes a ",
        "table for ordering, and check_constraints(x) evaluates them.\n",
        "The details: x$report; the whole summary: design_summary(x).\n",
        sep = "")
    if (all(check_report_deps())) {
        cat("Next: create_report(x, \"report.html\") writes an HTML report ",
            "of this design.\n", sep = "")
    }
    invisible(x)
}

# ---- summary() of primers and of design results (ticket E11-15)

#' Summary of Primers
#'
#' The number of primers, their directions and lengths, and the short
#' evaluation if the primers are evaluated: coverage, templates not covered
#' with the reason, and the constraints that the primers fail. This replaces
#' the data frame summary of all columns; use
#' \code{summary(as.data.frame(x))} for that.
#'
#' @param object A \code{Primers} object.
#' @param ... Not used.
#' @return An object of class \code{PrimerSummary}, a list with the entries
#' \code{oligos} (the numbers of forward and reverse sequences),
#' \code{lengths}, \code{degenerate}, \code{evaluation} (the
#' \code{set_summary()} or \code{NULL}) and \code{parameters} (the ranges of
#' the properties of the primers, as the summary of version 1 gave them).
#' @export
summary.Primers <- function(object, ...) {
    has <- function(x) !is.na(x) & x != ""
    forward <- as.character(object$Forward)
    reverse <- as.character(object$Reverse)
    lengths <- c(nchar(forward[has(forward)]), nchar(reverse[has(reverse)]))
    degeneracy <- c(sequence_degeneracies(forward[has(forward)]),
        sequence_degeneracies(reverse[has(reverse)]))
    ev <- if (nrow(object) > 0) evaluation_if_possible(object)
    structure(list(
        primers = nrow(object),
        oligos = c(fw = sum(has(forward)), rev = sum(has(reverse))),
        lengths = lengths, degenerate = sum(degeneracy > 1),
        evaluation = if (!is.null(ev)) set_summary(ev),
        failed = if (!is.null(ev)) failed_primer_count(ev$constraints),
        constraints = if (!is.null(ev)) ev$constraints,
        # the ranges of the properties that version 1 gave as the summary
        parameters = tryCatch(suppressWarnings(primer_set_parameter_stats(
            without_partners(object), get_analysis_mode(object), NULL)),
            error = function(e) NULL)
    ), class = "PrimerSummary")
}

#' @export
print.PrimerSummary <- function(x, ...) {
    oligos <- x$oligos[x$oligos > 0]
    what <- if (length(oligos) == 0) "none" else paste0(oligos, " ",
        c(fw = "forward", rev = "reverse")[names(oligos)], collapse = ", ")
    cat("Primers: ", x$primers, " (", what, " sequences; length ",
        range_text(x$lengths), "; ", x$degenerate, " degenerate)\n", sep = "")
    if (is.null(x$evaluation)) {
        cat("Not evaluated: check_constraints(primers, templates, settings) ",
            "computes coverage and constraints.\n", sep = "")
    } else {
        cat(paste0(evaluation_header(x$evaluation, x$failed, x$constraints),
            "\n"), sep = "")
    }
    invisible(x)
}

#' Summary of a Design Result
#'
#' The lines of \code{\link{design_summary}}: coverage, the size of the set,
#' the quality and what was not checked.
#'
#' @param object The result of \code{\link{design_primers}}.
#' @param ... Not used.
#' @return The summary, invisibly (see \code{\link{design_summary}}).
#' @export
summary.DesignResult <- function(object, ...) {
    design_summary(object)
}
