########
# Functions for formatted output.
###########

#' Format a Sequence for LateX output.
#'
#' Formats a sequence for LateX report output.
#'
#' @param seqs Character vector of sequences.
#' @return Formatted sequences.
#' @keywords internal
format.seqs.tex <- function(seqs) {
    # italicize ambiguous bases: the sequences hold letters only, so the
    # command needs no escaping; the table must be made with escape = FALSE
    ambig.bases <- tolower(setdiff(names(IUPAC_CODE_MAP), DNA_BASES))
    pattern <- paste0("([", paste(ambig.bases, collapse = ""), "])")
    gsub(pattern, "\\\\textit{\\1}", seqs)
}

#' Escape Text for LateX Output.
#'
#' Makes text safe for a table that is made without escaping, where some cells
#' hold LateX commands.
#'
#' @param text Character vector.
#' @return The text with the characters that LateX treats specially replaced.
#' @keywords internal
tex_escape <- function(text) {
    text <- as.character(text)
    text <- gsub("\\", "\001", text, fixed = TRUE)
    text <- gsub("([&%$#_{}])", "\\\\\\1", text)
    text <- gsub("~", "\\textasciitilde{}", text, fixed = TRUE)
    text <- gsub("^", "\\textasciicircum{}", text, fixed = TRUE)
    gsub("\001", "\\textbackslash{}", text, fixed = TRUE)
}

#' View the Evaluated Primers in the Report.
#'
#' Creates a formatted primers table for the report PDF, from the sites of the
#' evaluation (primers with several directions are shown as pairs).
#'
#' @param primer.df A \code{Primers} object.
#' @param template.df A \code{Templates} object.
#' @return A formatted primer table.
#' @keywords internal
view_primers_report <- function(primer.df, template.df) {
    mode.directionality <- get_analysis_mode(primer.df)
    # the sites of single primers; pairs are made below and show the coverage
    sites <- if (mode.directionality == "both") NULL else {
        set_sites(primer.df, template.df)
    }
    out.df <- pair_primers(primer.df, template.df)
    if (is.null(out.df) || nrow(out.df) == 0) {
        return(data.frame())
    }
    abbreviated <- abbreviate(as.character(out.df$ID),
        getOption("openPrimeR.plot_abbrev"))
    coverage <- paste0(round(out.df$Coverage_Ratio, 3) * 100, "%")
    if (mode.directionality == "both") {
        tab <- data.frame(ID = tex_escape(abbreviated),
            Forward = format.seqs.tex(out.df$Forward),
            Reverse = format.seqs.tex(out.df$Reverse),
            Coverage = tex_escape(coverage), stringsAsFactors = FALSE)
        rownames(tab) <- NULL
        return(tab)
    }
    direction <- mode.directionality
    sequence <- if (direction == "fw") out.df$Forward else out.df$Reverse
    mismatches <- position <- rep("", nrow(out.df))
    if (!is.null(sites)) {
        sites <- sites[sites$Direction == direction, , drop = FALSE]
        regions <- binding_regions_from_sites(sites, out.df, template.df,
            direction, direction)
        for (i in seq_len(nrow(out.df))) {
            own <- sites$Primer == out.df$ID[i]
            mismatches[i] <- iqr_text(sites$Number_of_mismatches[own])
            if (!is.null(regions)) {
                position[i] <- majority_range_text(
                    regions[regions$ID == out.df$ID[i], , drop = FALSE])
            }
        }
    }
    tab <- data.frame(ID = tex_escape(abbreviated),
        Sequence = format.seqs.tex(sequence), Coverage = tex_escape(coverage),
        Mismatches = tex_escape(mismatches), Position = tex_escape(position),
        stringsAsFactors = FALSE)
    tab[["$\\text{T}_\\text{m} [^{\\circ}\\text{C}]$"]] <-
        round(out.df$melting_temp, 2)
    rownames(tab) <- NULL
    tab
}

# The interquartile range of values as text such as "[0,2]"; "" without values.
iqr_text <- function(values) {
    values <- values[!is.na(values)]
    if (length(values) == 0) {
        return("")
    }
    range <- stats::quantile(values)
    paste0("[", paste0(round(range[c(2, 4)], 2), collapse = ","), "]")
}

# The binding range that most sites share, with its share, as in
# "-75 to -53 (100%)"; positions after the end of the region get a plus sign.
majority_range_text <- function(regions) {
    if (is.null(regions) || nrow(regions) == 0) {
        return("")
    }
    key <- paste(regions$Start, regions$End)
    counts <- sort(table(key), decreasing = TRUE)
    top <- names(counts)[1]
    bounds <- as.numeric(strsplit(top, " ")[[1]])
    signed <- ifelse(bounds > 0, paste0("+", bounds), as.character(bounds))
    paste0(signed[1], " to ", signed[2], " (",
        round(100 * counts[[1]] / length(key)), "%)")
}
