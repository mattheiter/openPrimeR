################ 
#' Copy Directories.
#'
#' Copies a directory to another location.
#' 
#' @param src.dir The directory to be copied.
#' @param dest.dir The target directory.
#' @param overwrite Overwrite existing files in \code{dest.dir}.
#' @return TRUE if copying was successful, FALSE otherwise.
#' @keywords internal
dir_copy <- function(src.dir, dest.dir, overwrite) {
    file.names <- dir(src.dir)
    dir.create(dest.dir, showWarnings = FALSE)
    return(file.copy(from = file.path(src.dir, file.names), to = dest.dir, overwrite = overwrite, 
        recursive = TRUE))
}

#' Rbind for Primer Data Frames.
#'
#' Merges all primer data frames in \code{primer.data} into one data frame.
#'
#' @param primer.data List with primer data frames.
#' @return A data frame containing all data in \code{primer.data}.
#' @keywords internal
rbind.primer.data <- function(primer.data) {
    if (length(primer.data) == 0 || all(vapply(primer.data, function(x) nrow(x) == 
        0, logical(1)))) {
        return(NULL)
    }
    # select non-zero primer sets
    idx <- vapply(primer.data, function(x) nrow(x) != 0, logical(1))
    run.names <- get_run_names(primer.data)[idx]
    unique.names <- make.unique(run.names)
    idx <- which(idx)
    names(primer.data)[idx] <- unique.names  # list names need to be unique for my_rbind!
    data <- my_rbind(primer.data[idx])
    return(data)
}
#' Smartbind preserving classes.
#'
#' Rbind allowing for column mismatch, retains the classes of the data frames.
#' Motivation: smartbind/rbind.fill only keep the data.frame class
#' but not additional classes.
#'
#' @param ... Data frames.
#' @return A data frame resulting from row binding of \code{...}.
#' @keywords internal
my_rbind <- function(...) {
    df <- rbind.fill(...)
    args <- list(...)
    classes <- vapply(args, function(x) class(x)[1], character(1))
    if (length(args) == 0) {
        return(NULL)
    }
    if (any(classes == "Templates")) {
       df <- Templates(df) 
    } 
    if (any(classes == "Primers")) {
        df <- Primers(df)
    }
    return(df)
}

#' Translation of Nucleotides.
#'
#' Translates a sequence in the given reading frame. A codon with IUPAC codes
#' gives the amino acid if all its variants give the same one, and \code{X}
#' otherwise.
#'
#' @param seq Character vector of single nucleotides (any case).
#' @param frame Number of nucleotides to skip at the start (0, 1 or 2).
#' @return Character vector of amino acids, \code{*} for a stop codon.
#' @keywords internal
translate_dna <- function(seq, frame = 0) {
    seq <- tolower(seq)
    n <- (length(seq) - frame) %/% 3
    if (n < 1) {
        return(character(0))
    }
    starts <- frame + 3 * (seq_len(n) - 1) + 1
    codons <- paste0(seq[starts], seq[starts + 1], seq[starts + 2])
    unique.codons <- unique(codons)
    amino <- vapply(unique.codons, function(codon) {
        variants <- tryCatch(expand_iupac(codon),
            error = function(e) NA_character_)
        if (anyNA(variants)) {
            return("X")
        }
        found <- unique(unname(GENETIC_CODE[toupper(variants)]))
        if (length(found) == 1) found else "X"
    }, character(1))
    unname(amino[match(codons, unique.codons)])
}

#' Matches of a Regular Expression and Its Groups.
#'
#' @param x Character vector.
#' @param pattern Regular expression with groups.
#' @return Character matrix with a row per element of \code{x}: the match and
#' the text of each group; \code{NA} where there is no match.
#' @keywords internal
match_groups <- function(x, pattern) {
    found <- regmatches(x, regexec(pattern, x))
    width <- max(c(1L, lengths(found)))
    do.call(rbind, lapply(found, function(match) {
        if (length(match) == 0) rep(NA_character_, width) else match
    }))
}

#' Check for Optional Packages.
#'
#' Stops with the packages to install if one of them is missing.
#'
#' @param packages Names of the packages.
#' @param what What the packages are needed for.
#' @return \code{TRUE}, invisibly.
#' @keywords internal
require_packages <- function(packages, what) {
    missing <- packages[!vapply(packages, requireNamespace, logical(1),
        quietly = TRUE)]
    if (length(missing) != 0) {
        stop("For ", what, ", please install the package",
            if (length(missing) > 1) "s " else " ",
            paste(sQuote(missing), collapse = ", "), ".", call. = FALSE)
    }
    invisible(TRUE)
}

#' Colours of the Plots.
#'
#' The first eight colours of five qualitative and sequential palettes of
#' ColorBrewer (https://colorbrewer2.org), so that the plots need no extra
#' package.
#'
#' @param n Number of colours, at most 8.
#' @param name Name of the palette: \code{"Accent"}, \code{"Blues"},
#' \code{"Set1"}, \code{"Set2"} or \code{"Set3"}.
#' @return Character vector of hex codes.
#' @keywords internal
brewer_colors <- function(n, name) {
    palettes <- list(
        Accent = c("#7FC97F", "#BEAED4", "#FDC086", "#FFFF99", "#386CB0",
            "#F0027F", "#BF5B17", "#666666"),
        Blues = c("#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1", "#6BAED6",
            "#4292C6", "#2171B5", "#084594"),
        Set1 = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
            "#FFFF33", "#A65628", "#F781BF"),
        Set2 = c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854",
            "#FFD92F", "#E5C494", "#B3B3B3"),
        Set3 = c("#8DD3C7", "#FFFFB3", "#BEBADA", "#FB8072", "#80B1D3",
            "#FDB462", "#B3DE69", "#FCCDE5"))
    if (!name %in% names(palettes)) {
        stop("Unknown palette '", name, "'.")
    }
    palettes[[name]][seq_len(min(n, 8))]
}

#' Percent Labels for Plot Axes.
#'
#' @param x Numeric vector of ratios.
#' @return Character vector such as \code{"45\%"}.
#' @keywords internal
percent_labels <- function(x) {
    paste0(format(round(100 * x, 1), trim = TRUE, drop0trailing = TRUE), "%")
}

#' Converts Text to Numbers Without Warnings.
#'
#' Text that is not a number gives \code{NA}, without the warning of
#' \code{as.numeric}.
#'
#' @param x A vector, text or numbers.
#' @return A numeric vector of the length of \code{x}.
#' @keywords internal
as_number <- function(x) {
    if (is.numeric(x)) {
        return(as.numeric(x))
    }
    x <- as.character(x)
    number <- "^\\s*[-+]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?\\s*$"
    ok <- !is.na(x) & (grepl(number, x) | trimws(x) %in% c("Inf", "-Inf"))
    out <- rep(NA_real_, length(x))
    out[ok] <- as.numeric(x[ok])
    out
}

#' Converts Text to Integers Without Warnings.
#'
#' @param x A vector, text or numbers.
#' @return An integer vector; values that are not numbers or do not fit give
#' \code{NA}.
#' @keywords internal
as_count <- function(x) {
    value <- trunc(as_number(x))
    value[!is.na(value) & abs(value) > .Machine$integer.max] <- NA_real_
    as.integer(value)
}

#' Smallest and Largest Value Without Warnings.
#'
#' @param x A numeric vector.
#' @return The minimum (\code{Inf} if there is no value) or the maximum
#' (\code{-Inf} if there is none), ignoring \code{NA}.
#' @name extreme_value
#' @keywords internal
NULL

#' @rdname extreme_value
smallest <- function(x) {
    if (all(is.na(x))) Inf else min(x, na.rm = TRUE)
}

#' @rdname extreme_value
largest <- function(x) {
    if (all(is.na(x))) -Inf else max(x, na.rm = TRUE)
}

#' Status Message
#'
#' A message about progress or status. The option \code{openPrimeR.verbose}
#' (default \code{TRUE}) set to \code{FALSE} silences these messages; warnings
#' and errors are not affected.
#'
#' @param ... Passed to \code{\link[base]{message}}.
#' @return \code{NULL}, invisibly.
#' @keywords internal
say <- function(...) {
    if (isTRUE(getOption("openPrimeR.verbose", TRUE))) {
        message(...)
    }
    invisible(NULL)
}
