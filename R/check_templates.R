# Sanity check of the templates before a design or an evaluation (ticket
# E9-28). It changes nothing: it reports what looks wrong, as a table.

finding <- function(severity, check, template, message) {
    data.frame(severity = rep(severity, length(template)),
        check = rep(check, length(template)), template = template,
        message = message, stringsAsFactors = FALSE)
}

# one finding for a set of templates: how many and which ones
set_finding <- function(severity, check, ids, what, advice = "") {
    if (length(ids) == 0) {
        return(NULL)
    }
    shown <- paste(utils::head(ids, 3), collapse = ", ")
    more <- if (length(ids) > 3) paste0(" and ", length(ids) - 3, " more")
    text <- paste0(length(ids), " templates ", what, " (", shown, more, ").")
    if (nzchar(advice)) {
        text <- paste(text, advice)
    }
    finding(severity, check, NA_character_, text)
}

#' Check the Templates
#'
#' Looks for what is wrong with a set of templates before primers are designed
#' or evaluated, and returns the findings as a table. Nothing is changed in the
#' templates. \code{\link{design_primers}} and \code{\link{evaluate_set}} call
#' it and warn about its findings.
#'
#' Errors are findings that make a result meaningless: no templates, empty or
#' duplicated IDs, characters that are not nucleotide codes, a binding region
#' that lies outside its template. Warnings are findings that distort a result
#' and that you should look at:
#' \describe{
#' \item{ambiguous}{Bases other than A, C, G and T inside a binding region.
#' A warning if more than 20 percent of the templates have them, else a note.}
#' \item{identical}{Identical sequences, which count several times in the
#' coverage.}
#' \item{length}{Lengths far from the median of the set (partial records, or
#' sequences of different genes).}
#' \item{ends}{Different makeup at the ends where the primers bind: the first
#' (forward) or last (reverse) bases of the template resemble those of no other
#' template, as they do for partial sequences.}
#' \item{frame}{An expressed region without a reading frame, or a coding
#' sequence whose length is not a multiple of three. That a coding sequence does
#' not start with a start codon is a note only: fragments of proteins do not.}
#' \item{short}{A template shorter than its binding region.}
#' }
#'
#' @param template.df A \code{Templates} object.
#' @param direction \code{"fw"}, \code{"rev"} or \code{"both"}: the binding
#' regions that are checked.
#' @param length_range The range of lengths, as multiples of the median
#' length, that raises no \code{length} finding.
#' @param end_window The number of bases at the ends that are compared.
#' @param end_identity The identity (from 0 to 1) that the end of a template
#' must reach with the most similar other template, below which it raises an
#' \code{ends} finding.
#' @return A data frame of class \code{TemplateChecks} with one row for each
#' finding: \code{severity} (\code{error}, \code{warning}, \code{note}),
#' \code{check},
#' \code{template} (the ID, or \code{NA} for a finding about several), and
#' \code{message}. It has no rows if nothing looks wrong.
#' @export
#' @examples
#' file <- example_file("Homo_sapiens_TRBV_templates.fasta")
#' templates <- assign_binding_regions(read_templates(file))
#' check_templates(templates)
check_templates <- function(template.df, direction = c("both", "fw", "rev"),
    length_range = c(0.5, 1.5), end_window = 20L, end_identity = 0.5) {
    direction <- match.arg(direction)
    directions <- if (direction == "both") c("fw", "rev") else direction
    if (!is(template.df, "Templates")) {
        stop("Please supply a valid template data frame.", call. = FALSE)
    }
    found <- list(check_input(template.df))
    if (any(found[[1]]$severity == "error")) {
        return(as_checks(found))
    }
    unset <- unset_directions(template.df, directions)
    if (length(unset) != 0) {
        found[[2]] <- finding("note", "regions", NA_character_, paste0(
            "no binding region is set for ",
            paste(direction_words[unset], collapse = " and "), " primers. ",
            "Set it with assign_binding_regions()."))
    }
    directions <- setdiff(directions, unset)
    for (side in directions) {
        found[[length(found) + 1]] <- check_regions(template.df, side)
    }
    found <- c(found, list(
        check_identical(template.df),
        check_lengths(template.df, length_range),
        check_frames(template.df, directions)))
    ends <- lapply(directions, function(side) {
        check_ends(template.df, side, end_window, end_identity)
    })
    as_checks(c(found, ends))
}

as_checks <- function(found) {
    table <- do.call(rbind, found)
    if (is.null(table)) {
        table <- finding(character(0), character(0), character(0),
            character(0))
    }
    rownames(table) <- NULL
    class(table) <- c("TemplateChecks", "data.frame")
    table
}

check_input <- function(template.df) {
    if (nrow(template.df) == 0) {
        none <- "There are no templates."
        return(finding("error", "input", NA_character_, none))
    }
    ids <- as.character(template.df$ID)
    bad <- is.na(ids) | !nzchar(trimws(ids))
    out <- set_finding("error", "input", which(bad), "have no ID")
    twice <- unique(ids[duplicated(ids)])
    shared <- "share an ID, which makes tables ambiguous"
    out <- rbind(out, set_finding("error", "input", twice, shared))
    sequence <- toupper(as.character(template.df$Sequence))
    odd <- grepl("[^ACGTURYSWKMBDHVN]", sequence)
    letters <- "have characters that are not nucleotide codes"
    rbind(out, set_finding("error", "input", ids[odd], letters))
}

region_bounds <- function(template.df, side) {
    start <- template.df[[paste0("Allowed_Start_", side)]]
    end <- template.df[[paste0("Allowed_End_", side)]]
    if (is.null(start) || is.null(end)) {
        return(NULL)
    }
    list(start = start, end = end)
}

check_regions <- function(template.df, side) {
    bounds <- region_bounds(template.df, side)
    if (is.null(bounds)) {
        return(NULL)
    }
    ids <- as.character(template.df$ID)
    size <- nchar(as.character(template.df$Sequence))
    set <- !is.na(bounds$start) & !is.na(bounds$end)
    wrong <- bounds$end > size | bounds$start < 1 | bounds$start > bounds$end
    outside <- set & wrong
    out <- set_finding("error", "regions", ids[outside],
        paste0("have a ", side, " binding region outside the template"))
    sequence <- toupper(as.character(template.df$Sequence))
    inside <- which(set & !outside)
    region <- substr(sequence[inside], bounds$start[inside],
        bounds$end[inside])
    ambiguous <- grepl("[^ACGT]", region)
    what <- paste0("have bases other than A, C, G, T in the ", side,
        " binding region")
    advice <- paste("A primer base matches such a base if it matches any base",
        "it stands for, and a mismatch in a coding region counts only if no",
        "possible base changes an amino acid. Coverage there is a best case.")
    # a few templates change little; many make the coverage a best case
    severity <- if (length(ambiguous) > 0 && mean(ambiguous) > 0.2) {
        "warning"
    } else {
        "note"
    }
    more <- set_finding(severity, "ambiguous", ids[inside][ambiguous], what,
        advice)
    rbind(out, more)
}

check_identical <- function(template.df) {
    sequence <- toupper(as.character(template.df$Sequence))
    twice <- duplicated(sequence)
    set_finding("warning", "identical", as.character(template.df$ID)[twice],
        "repeat the sequence of an earlier template",
        "They count several times in the coverage: remove the copies.")
}

check_lengths <- function(template.df, length_range) {
    size <- nchar(as.character(template.df$Sequence))
    if (length(size) < 5) {
        return(NULL)
    }
    typical <- stats::median(size)
    odd <- size < length_range[1] * typical | size > length_range[2] * typical
    set_finding("warning", "length", as.character(template.df$ID)[odd],
        paste0("are far from the median length of ", typical, " bp"),
        "Partial records or other genes?")
}

check_frames <- function(template.df, directions) {
    ids <- as.character(template.df$ID)
    out <- NULL
    for (side in directions) {
        coding <- template_coding(template.df, side)
        what <- paste0("are expressed in the ", side, " binding region but ",
            "have no reading frame")
        advice <- "Mismatched binding events do not count on them."
        unknown <- ids[coding$source == "unknown"]
        more <- set_finding("warning", "frame", unknown, what, advice)
        out <- rbind(out, more)
    }
    sequence <- toupper(as.character(template.df$Sequence))
    anchored <- template.df[["Anchored_fw"]]
    if (!is.null(anchored)) {
        first <- template.df[["Coding_Start"]]
        first <- if (is.null(first)) rep(1L, length(ids)) else first
        first[is.na(first)] <- 1L
        no_start <- anchored %in% TRUE &
            substr(sequence, first, first + 2L) != "ATG"
        what <- "do not start with a start codon at the start of the region"
        advice <- "Fine for a fragment of a protein; else check 'coding.start'."
        more <- set_finding("note", "frame", ids[no_start], what, advice)
        out <- rbind(out, more)
    }
    if (!is.null(template.df[["Anchored_rev"]])) {
        first <- template.df[["Coding_Start"]]
        first <- if (is.null(first)) rep(1L, length(ids)) else first
        first[is.na(first)] <- 1L
        last <- template.df[["Coding_End"]]
        last <- if (is.null(last)) nchar(sequence) else last
        last[is.na(last)] <- nchar(sequence)[is.na(last)]
        shifted <- template.df[["Anchored_rev"]] %in% TRUE &
            (last - first + 1L) %% 3L != 0L
        what <- "have a coding sequence whose length is not a multiple of three"
        advice <- "Check 'coding.start' and 'coding.end'."
        more <- set_finding("warning", "frame", ids[shifted], what, advice)
        out <- rbind(out, more)
    }
    out
}

# The identity of the bases at an end of a template with the most similar
# other template. A template whose end resembles none of the others (a partial
# sequence that starts or ends elsewhere) stands out, while the members of a
# diverse set each have relatives.
check_ends <- function(template.df, side, window, cutoff) {
    sequence <- toupper(as.character(template.df$Sequence))
    size <- nchar(sequence)
    if (length(sequence) < 5 || min(size) < window) {
        return(NULL)
    }
    bounds <- region_bounds(template.df, side)
    from <- if (side == "fw") {
        if (is.null(bounds)) rep(1L, length(sequence)) else bounds$start
    } else {
        (if (is.null(bounds)) size else bounds$end) - window + 1L
    }
    from[is.na(from)] <- 1L
    from <- pmax(1L, pmin(from, size - window + 1L))
    part <- substr(sequence, from, from + window - 1L)
    letters <- do.call(rbind, strsplit(part, ""))
    # at most 500 templates serve as the others, evenly spread
    count <- min(500, nrow(letters))
    others <- unique(round(seq(1, nrow(letters), length.out = count)))
    best <- rep(0, nrow(letters))
    # one column per template: comparing with a column needs no sweep()
    columns <- t(letters)
    for (other in others) {
        identity <- colMeans(columns == columns[, other])
        identity[other] <- 0
        best <- pmax(best, identity)
    }
    low <- best < cutoff
    what <- paste0("have ", if (side == "fw") "first" else "last", " ", window,
        " bases, where the ", side, " primers bind, that resemble no other ",
        "template")
    # a single odd template is a note, a group of them a warning
    group <- sum(low) >= max(2, 0.05 * length(low))
    severity <- if (group) "warning" else "note"
    set_finding(severity, "ends", as.character(template.df$ID)[low], what,
        "Partial sequences, or sequences of other genes?")
}

#' @export
print.TemplateChecks <- function(x, ...) {
    if (nrow(x) == 0) {
        cat("No findings: the templates look fine.\n")
        return(invisible(x))
    }
    counts <- table(x$severity)
    cat("Findings: ", paste(counts, names(counts), collapse = ", "), "\n",
        sep = "")
    for (i in seq_len(nrow(x))) {
        who <- if (is.na(x$template[i])) "" else paste0(x$template[i], " ")
        line <- paste0("[", x$severity[i], "] ", x$check[i], ": ", who,
            x$message[i])
        cat(line, "\n", sep = "")
    }
    invisible(x)
}

# Runs the check for design_primers and evaluate_set and signals its findings:
# errors always stop; warnings are a warning of class openPrimeR_input_warning
# (check = "warn"), an error (check = "error") or not looked for
# (check = "none"). The table is returned.
run_template_checks <- function(template.df, direction,
    check = getOption("openPrimeR.check", "warn")) {
    check <- match.arg(check, c("warn", "error", "none"))
    if (check == "none") {
        return(NULL)
    }
    found <- check_templates(template.df, direction)
    errors <- found[found$severity == "error", , drop = FALSE]
    if (nrow(errors) > 0) {
        stop("The templates cannot be used: ",
            paste(errors$message, collapse = " "), call. = FALSE)
    }
    warned <- found[found$severity == "warning", , drop = FALSE]
    if (nrow(warned) > 0) {
        text <- paste0("The template check found points to review: ",
            paste0(warned$check, ": ", warned$message, collapse = " "),
            " Use check_templates() for the list and 'check = \"none\"' to ",
            "skip this check.")
        if (check == "error") {
            stop(text, call. = FALSE)
        }
        classes <- c("openPrimeR_input_warning", "warning", "condition")
        condition <- structure(class = classes,
            list(message = text, call = NULL))
        warning(condition)
    }
    found
}
