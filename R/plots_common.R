# Shared pieces of the plots (ticket E10-18): one theme, one palette and one
# way to shorten identifiers.

#' Shorten Identifiers for Plot Labels
#'
#' Shortens identifiers to at most \code{max.length} characters. A prefix or
#' suffix that all identifiers share is removed first, because it tells
#' nothing in a plot. Longer identifiers are cut in the middle, so that both
#' the start and the end stay visible. The result is unique: identifiers that
#' differ never end up with the same label.
#'
#' @param x A character vector of identifiers.
#' @param max.length The longest label.
#' @return A character vector of the length of \code{x}.
#' @keywords internal
short_ids <- function(x, max.length = NULL) {
    if (is.null(max.length)) {
        max.length <- getOption("openPrimeR.plot_abbrev", 15)
    }
    x <- as.character(x)
    keys <- unique(x[!is.na(x)])
    labels <- keys
    if (length(keys) > 1) {
        labels <- strip_shared_ends(labels)
    }
    labels <- vapply(labels, cut_middle, character(1), max.length = max.length,
        USE.NAMES = FALSE)
    # distinct identifiers keep distinct labels
    dup <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
    if (any(dup)) {
        stem <- substr(labels[dup], 1, max(1, max.length - 3))
        labels[dup] <- paste0(stem, "~", seq_along(stem))
    }
    labels[match(x, keys)]
}

# remove the prefix and the suffix that all strings share, up to the last
# separator so that no word is cut
strip_shared_ends <- function(x) {
    split <- strsplit(x, "")
    n <- min(lengths(split))
    same <- function(chars) {
        length(unique(chars)) == 1
    }
    pre <- 0
    while (pre < n - 1 && same(vapply(split, `[`, "", pre + 1))) {
        pre <- pre + 1
    }
    prefix <- substr(x[1], 1, pre)
    cut <- regexpr("[^|_ :.*-]*$", prefix)
    pre <- if (cut > 0) cut - 1 else pre
    suf <- 0
    last <- function(s) s[length(s) - suf]
    while (suf < n - pre - 1 && same(vapply(split, last, ""))) {
        suf <- suf + 1
    }
    suffix <- substring(x[1], nchar(x[1]) - suf + 1)
    keep <- regexpr("^[^|_ :.*-]*", suffix)
    suf <- suf - attr(keep, "match.length")
    out <- substr(x, pre + 1, nchar(x) - suf)
    out[nchar(out) == 0] <- x[nchar(out) == 0]
    out
}

cut_middle <- function(x, max.length) {
    if (is.na(x) || nchar(x) <= max.length) {
        return(x)
    }
    keep <- max(max.length - 1, 2)
    head <- ceiling(keep * 2 / 3)
    paste0(substr(x, 1, head), "…",
        substring(x, nchar(x) - (keep - head) + 1))
}

#' Colours of the Plots
#'
#' A palette that stays distinguishable for people with colour vision
#' deficiency (Okabe and Ito).
#'
#' @param n The number of colours. Beyond eight, the colours are recycled with
#' a warning-free fallback to interpolation.
#' @return A vector of colours.
#' @keywords internal
plot_palette <- function(n = 8) {
    base <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9",
        "#D55E00", "#F0E442", "#000000")
    if (n <= length(base)) {
        return(base[seq_len(n)])
    }
    grDevices::colorRampPalette(base)(n)
}

# the two states used by many plots
plot_state_colors <- function() {
    c(covered = "#0072B2", uncovered = "#D9D9D9", fail = "#D55E00",
        pass = "#009E73")
}

#' Theme of the openPrimeR Plots
#'
#' A light theme with horizontal labels and no panel background, used by all
#' plots of the package.
#'
#' @param base.size The base font size.
#' @return A \code{ggplot2} theme.
#' @keywords internal
theme_openprimer <- function(base.size = 11) {
    ggplot2::theme_minimal(base_size = base.size) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold"),
            axis.text = ggplot2::element_text(colour = "grey10"),
            axis.title = ggplot2::element_text(colour = "grey10"),
            strip.text = ggplot2::element_text(face = "bold", hjust = 0,
                colour = "grey10"),
            legend.text = ggplot2::element_text(colour = "grey10"),
            plot.subtitle = ggplot2::element_text(colour = "grey25"),
            plot.title.position = "plot",
            plot.caption = ggplot2::element_text(colour = "grey40"),
            panel.grid.minor = ggplot2::element_blank(),
            legend.title = ggplot2::element_text(face = "bold"),
            legend.position = "bottom")
}

#' Readable Names of the Constraints
#'
#' Names for the labels of plots. Constraints that are not known keep their
#' short name.
#'
#' @param ids Constraint identifiers, e.g. \code{gc_ratio}.
#' @param fallback Names for the unknown identifiers, one per identifier.
#' @return A character vector of the length of \code{ids}.
#' @keywords internal
constraint_labels <- function(ids, fallback = ids) {
    known <- c(
        primer_length = "Primer length",
        gc_clamp = "GC clamp",
        gc_ratio = "GC content",
        no_runs = "Base runs",
        no_repeats = "Base repeats",
        melting_temp_range = "Melting temperature",
        self_dimerization = "Self dimers",
        secondary_structure = "Hairpins",
        primer_coverage = "Amplifies templates",
        melting_temp_diff = "Tm spread",
        cross_dimerization = "Cross dimers")
    out <- unname(known[as.character(ids)])
    out[is.na(out)] <- fallback[is.na(out)]
    out
}
