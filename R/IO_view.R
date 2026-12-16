########
# Functions for formatted output.
###########

#' Format Sequences for the HTML Report.
#'
#' Marks the ambiguous bases of sequences in italics.
#'
#' @param seqs Character vector of sequences, as text (not escaped).
#' @return The sequences as HTML.
#' @keywords internal
format_seqs_html <- function(seqs) {
    ambig.bases <- tolower(setdiff(names(IUPAC_CODE_MAP), DNA_BASES))
    pattern <- paste0("([", paste(ambig.bases, collapse = ""), "])")
    gsub(pattern, "<i>\\1</i>", html_escape(seqs))
}

#' Escape Text for the HTML Report.
#'
#' Makes text safe for a table that is made without escaping, where some cells
#' hold HTML tags.
#'
#' @param text Character vector.
#' @return The text with \code{&}, \code{<} and \code{>} replaced.
#' @keywords internal
html_escape <- function(text) {
    text <- as.character(text)
    text <- gsub("&", "&amp;", text, fixed = TRUE)
    text <- gsub("<", "&lt;", text, fixed = TRUE)
    gsub(">", "&gt;", text, fixed = TRUE)
}

#' View the Evaluated Primers in the Report.
#'
#' Creates the snapshot table of primers for the HTML report: the sequences,
#' the share of the templates that each primer (or pair) amplifies and, for
#' single primers, the melting temperature. Primers of both directions are
#' shown as pairs.
#'
#' @param primer.df A \code{Primers} object.
#' @param template.df A \code{Templates} object.
#' @param set The primers whose pools are listed, if they differ from
#' \code{primer.df} (which lacks the partners in the report).
#' @return A data frame whose cells are HTML.
#' @keywords internal
view_primers_report <- function(primer.df, template.df,
    set = primer.df) {
    mode.directionality <- get_analysis_mode(primer.df)
    out.df <- pair_primers(primer.df, template.df)
    if (is.null(out.df) || nrow(out.df) == 0) {
        return(data.frame())
    }
    abbreviated <- cut_text(as.character(out.df$ID), 32L)
    share <- paste0(round(out.df$Coverage_Ratio * 100, 1), "%")
    if (mode.directionality == "both") {
        tab <- data.frame(ID = html_escape(abbreviated),
            Forward = format_seqs_html(out.df$Forward),
            Reverse = format_seqs_html(out.df$Reverse),
            Amplification = share, stringsAsFactors = FALSE)
        rownames(tab) <- NULL
        tab$Pools <- pools_of_rows(out.df, set)
        return(tab)
    }
    sequence <- if (mode.directionality == "fw") {
        out.df$Forward
    } else {
        out.df$Reverse
    }
    tab <- data.frame(ID = html_escape(abbreviated),
        Sequence = format_seqs_html(sequence), Amplification = share,
        stringsAsFactors = FALSE)
    tab[["T<sub>m</sub> [&deg;C]"]] <- round(out.df$melting_temp, 1)
    rownames(tab) <- NULL
    tab$Pools <- pools_of_rows(out.df, set)
    tab
}

# The pools of each row of a table of primers (or pairs): those that hold a
# primer with its forward sequence and one with its reverse sequence. NULL,
# which adds no column, without pools. `set` is the set that was divided.
pools_of_rows <- function(rows, set) {
    pools <- current_pools(set)
    if (is.null(pools)) {
        return(NULL)
    }
    at <- match(pools$primers$primer, as.character(set$ID))
    with_sequence <- function(column, value) {
        pools$primers$pool[as.character(set[[column]])[at] == value]
    }
    vapply(seq_len(nrow(rows)), function(i) {
        found <- unique(pools$primers$pool)
        for (column in c("Forward", "Reverse")) {
            value <- as.character(rows[[column]])[i]
            if (value != "") {
                found <- intersect(found, with_sequence(column, value))
            }
        }
        paste(found, collapse = ", ")
    }, character(1))
}
