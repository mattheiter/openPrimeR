# Simple tables (ticket E11-08): a primer table needs only an identifier and a
# sequence, a template table an identifier and a sequence. All other columns
# are derived when they are missing.

#' Columns Missing from a Table
#'
#' @param table A data frame.
#' @param what \code{"primer"} or \code{"template"}.
#' @param needed The names of the columns that the table needs.
#' @param alternatives Whether one of the columns suffices.
#' @return Nothing; stops with a message that names the missing columns and the
#' columns found.
#' @keywords internal
stop_missing_columns <- function(table, what, needed, alternatives = FALSE) {
    found <- paste0("'", names(table), "'", collapse = ", ")
    joined <- if (alternatives) " or " else " and "
    columns <- paste0("'", needed, "'", collapse = joined)
    stop("A ", what, " table needs the column(s) ", columns,
        ". The table has the columns ",
        if (length(table) == 0) "(none)" else found, ".", call. = FALSE)
}

#' Sequences by Direction
#'
#' Turns the columns \code{Sequence} and \code{Direction} of a primer table into
#' the columns \code{Forward} and \code{Reverse}.
#'
#' @param p A primer table with a column \code{Sequence}.
#' @return The table with \code{Forward} and \code{Reverse} instead.
#' @keywords internal
sequences_by_direction <- function(p) {
    if (any(c("Forward", "Reverse") %in% names(p))) {
        stop("A primer table has either the columns 'Sequence' and ",
            "'Direction' or the columns 'Forward' and 'Reverse', not both.",
            call. = FALSE)
    }
    if (!"Direction" %in% names(p)) {
        stop("A primer table with the column 'Sequence' needs the column ",
            "'Direction' (fw or rev).", call. = FALSE)
    }
    # the words that read_primers() knows at the end of a name
    given <- tolower(trimws(as.character(p$Direction)))
    fw <- given %in% c("fw", "fwd", "for", "forward", "f", "sense")
    rev <- given %in% c("rev", "reverse", "r", "antisense")
    if (!all(fw | rev)) {
        stop("Unknown primer direction: ",
            paste0("'", unique(p$Direction[!fw & !rev]), "'", collapse = ", "),
            ". Give 'fw' or 'rev'.", call. = FALSE)
    }
    sequences <- as.character(p$Sequence)
    p$Forward <- ifelse(fw, sequences, "")
    p$Reverse <- ifelse(rev, sequences, "")
    p$Sequence <- NULL
    p$Direction <- NULL  # derived again from the sequences
    p
}

#' Complete a Primer Table
#'
#' @param primer.df A data frame with the column \code{ID} and at least one of
#' \code{Forward} and \code{Reverse}, or \code{Sequence} with \code{Direction}.
#' @param run The name of the run when the table has none.
#' @return The table with all columns of a \code{Primers} object.
#' @keywords internal
complete_primer_table <- function(primer.df, run = "Primers") {
    p <- as.data.frame(primer.df, stringsAsFactors = FALSE)
    if (!"ID" %in% names(p)) {
        stop("A primer table needs the column 'ID' and the column ",
            "'Forward' or 'Reverse'. The table has the columns ",
            paste0("'", names(p), "'", collapse = ", "), ".", call. = FALSE)
    }
    if ("Sequence" %in% names(p)) {
        p <- sequences_by_direction(p)
    }
    if (!any(c("Forward", "Reverse") %in% names(p))) {
        stop_missing_columns(p, "primer", c("Forward", "Reverse"), TRUE)
    }
    for (column in c("Forward", "Reverse")) {
        p[[column]] <- if (is.null(p[[column]])) rep("", nrow(p)) else
            as.character(p[[column]])
        p[[column]][is.na(p[[column]])] <- ""
    }
    p$ID <- as.character(p$ID)
    directions <- ifelse(nchar(p$Forward) != 0 & nchar(p$Reverse) != 0, "both",
        ifelse(nchar(p$Forward) != 0, "fw", "rev"))
    derived <- list(
        Identifier = paste0(seq_len(nrow(p)), directions),
        primer_length_fw = nchar(p$Forward),
        primer_length_rev = nchar(p$Reverse),
        Direction = directions,
        Degeneracy_fw = sequence_degeneracies(p$Forward),
        Degeneracy_rev = sequence_degeneracies(p$Reverse),
        Run = rep(run, nrow(p))
    )
    for (column in names(derived)) {
        if (is.null(p[[column]])) {
            p[[column]] <- derived[[column]]
        }
    }
    p$Run <- as.character(p$Run)
    p$Direction <- as.character(p$Direction)
    first <- c("Identifier", "ID", "Forward", "Reverse")
    p <- p[, c(first, setdiff(names(p), first)), drop = FALSE]
    for (column in c("Identifier", "ID")) {
        if (!is.factor(p[[column]])) {
            values <- as.character(p[[column]])
            p[[column]] <- factor(values, levels = unique(values))
        }
    }
    p
}

#' Complete a Template Table
#'
#' @param template.df A data frame with the columns \code{ID} and
#' \code{Sequence}.
#' @param run The name of the run when the table has none.
#' @return The table with all columns of a \code{Templates} object. The
#' templates have no binding region unless the table gives one.
#' @keywords internal
complete_template_table <- function(template.df, run = "Templates") {
    d <- as.data.frame(template.df, stringsAsFactors = FALSE)
    if (!all(c("ID", "Sequence") %in% names(d))) {
        stop_missing_columns(d, "template", c("ID", "Sequence"))
    }
    d$ID <- as.character(d$ID)
    d$Sequence <- as.character(d$Sequence)
    derived <- list(
        Header = paste0(">", d$ID),
        Identifier = seq_len(nrow(d)),
        Sequence_Length = nchar(d$Sequence),
        Group = rep("default", nrow(d)),
        InputSequence = d$Sequence,
        Run = rep(run, nrow(d))
    )
    for (column in names(derived)) {
        if (is.null(d[[column]])) {
            d[[column]] <- derived[[column]]
        }
    }
    d$Group <- as.character(d$Group)
    d$Run <- as.character(d$Run)
    if (nrow(d) != 0) {
        leaders <- create_uniform_leaders(c(1, 1), c(1, 1), d, "-")
        regions <- clear_regions(leaders, c("fw", "rev"))
        for (column in setdiff(names(regions), names(d))) {
            d[[column]] <- regions[[column]]
        }
    }
    last <- c("Sequence", "InputSequence", "Run")
    d[, c(setdiff(names(d), last), last), drop = FALSE]
}

# a table is passed on to the constructors when it is not yet complete
is_table_argument <- function(args) {
    length(args) == 1 && is.data.frame(args[[1]]) && is.null(names(args))
}
