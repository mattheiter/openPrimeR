# Reading frames of templates. A mismatched primer writes its sequence into the
# product, so where a binding region is expressed, a binding event with
# mismatches counts only if it changes no amino acid. The templates say what is
# expressed and how it is translated, in the columns Expressed_fw,
# Expressed_rev, Reading_Frame and Coding_Start.

#' Reading Frames of Templates
#'
#' Says for each template whether a binding region is expressed and, if so, how
#' its forward strand is translated. A column \code{Expressed_fw} or
#' \code{Expressed_rev} of \code{FALSE} declares a region as not expressed;
#' regions are expressed otherwise. The codons are those from
#' \code{Coding_Start} on if it is given, with everything before it not
#' translated, else those of \code{Reading_Frame}, else those of the only frame
#' in which the sequence has no stop codon (a stop codon at the very end of the
#' sequence is the end of the coding sequence and does not count). A
#' \code{Coding_End} ends the sequence that is searched.
#'
#' @param template.df Template data frame.
#' @param direction \code{fw} or \code{rev}, the binding region.
#'
#' @return A data frame with one row per template: \code{state} (0 not
#' expressed, 1 expressed with unknown codons, 2 expressed with codons),
#' \code{begin}, the first translated position counted from 0, \code{phase},
#' codons starting at positions \code{phase + 3 k}, and \code{source}, how the
#' codons were obtained.
#' @keywords internal
template_coding <- function(template.df, direction = c("fw", "rev")) {
    direction <- match.arg(direction)
    n <- nrow(template.df)
    column <- function(name) {
        if (name %in% colnames(template.df)) {
            template.df[[name]]
        } else {
            rep(NA, n)
        }
    }
    expressed <- !column(paste0("Expressed_", direction)) %in% FALSE
    start <- as.integer(column("Coding_Start"))
    frame <- as.integer(column("Reading_Frame"))
    result <- data.frame(state = rep(1L, n), begin = rep(0L, n),
        phase = rep(0L, n), source = rep("unknown", n),
        stringsAsFactors = FALSE)
    result$source[!expressed] <- "not expressed"
    result$state[!expressed] <- 0L

    from.start <- expressed & !is.na(start)
    result$begin[from.start] <- start[from.start] - 1L
    result$phase[from.start] <- (start[from.start] - 1L) %% 3L
    result$source[from.start] <- "coding start"

    from.frame <- expressed & is.na(start) & !is.na(frame)
    result$phase[from.frame] <- frame[from.frame]
    result$source[from.frame] <- "reading frame"

    open <- which(expressed & is.na(start) & is.na(frame))
    if (length(open) > 0) {
        sequences <- as.character(template.df$Sequence[open])
        # the part after the coding end (a 3' UTR) does not decide the frame
        last <- as.integer(column("Coding_End"))[open]
        cut <- !is.na(last)
        sequences[cut] <- substr(sequences[cut], 1L, last[cut])
        names(sequences) <- template.df$ID[open]
        detected <- rcpp_reading_frames(sequences, core_threads())
        found <- open[!is.na(detected)]
        result$phase[found] <- detected[!is.na(detected)]
        result$source[found] <- "detected"
    }
    known <- c("coding start", "reading frame", "detected")
    result$state[result$source %in% known] <- 2L
    result
}

#' Warning about Unknown Reading Frames
#'
#' @param template.df Template data frame.
#' @param directions The binding regions that are searched.
#'
#' @return Nothing; warns if mismatched events cannot count on some templates.
#' @keywords internal
warn_unknown_frames <- function(template.df, directions) {
    if (isTRUE(getOption("openPrimeR.frames_reported"))) {
        return(invisible(NULL))
    }
    unknown <- lapply(directions, function(direction) {
        which(template_coding(template.df, direction)$source == "unknown")
    })
    unknown <- sort(unique(unlist(unknown)))
    if (length(unknown) == 0) {
        return(invisible(NULL))
    }
    listed <- paste(utils::head(template.df$ID[unknown], 10), collapse = ", ")
    if (length(unknown) > 10) {
        listed <- paste0(listed, " and ", length(unknown) - 10, " more")
    }
    warning("The reading frame is unknown for ", length(unknown),
        " templates (", listed, "), so binding events with mismatches do not ",
        "count on them. Supply 'reading.frame' or 'coding.start' to ",
        "assign_binding_regions, or declare the binding region as not ",
        "expressed with 'expressed.fw' or 'expressed.rev'.", call. = FALSE)
}

#' Setting the Coding Columns of Templates
#'
#' @param template.df Template data frame.
#' @param expressed.fw,expressed.rev \code{NULL} to leave the column as it is,
#' or \code{TRUE} or \code{FALSE}, for all templates or one per template.
#' @param reading.frame \code{NULL}, or 0, 1, 2 or \code{NA} (detect), for all
#' templates or one per template.
#' @param coding.start \code{NULL}, or the position of the first base of the
#' first codon or \code{NA}, for all templates or one per template.
#' @param coding.end \code{NULL}, or the position of the last base to express
#' or \code{NA} (the end of the template), for all templates or one per
#' template.
#'
#' @return \code{template.df} with the columns set.
#' @keywords internal
set_coding_columns <- function(template.df, expressed.fw = NULL,
    expressed.rev = NULL, reading.frame = NULL, coding.start = NULL,
    coding.end = NULL) {
    n <- nrow(template.df)
    per_template <- function(values, name) {
        if (!length(values) %in% c(1L, n)) {
            stop("'", name, "' must have one value or one per template.",
                call. = FALSE)
        }
        rep_len(values, n)
    }
    flags <- list(Expressed_fw = expressed.fw, Expressed_rev = expressed.rev)
    for (name in names(flags)) {
        values <- flags[[name]]
        if (is.null(values)) {
            next
        }
        if (!is.logical(values) || anyNA(values)) {
            stop("'expressed.fw' and 'expressed.rev' must be TRUE or FALSE.",
                call. = FALSE)
        }
        template.df[[name]] <- per_template(values, tolower(name))
    }
    if (!is.null(reading.frame)) {
        if (!all(reading.frame %in% c(0, 1, 2, NA))) {
            stop("'reading.frame' must be 0, 1, 2 or NA.", call. = FALSE)
        }
        frames <- per_template(reading.frame, "reading.frame")
        template.df$Reading_Frame <- as.integer(frames)
    }
    if (!is.null(coding.start)) {
        starts <- per_template(coding.start, "coding.start")
        valid <- is.na(starts) |
            starts %% 1 == 0 & starts >= 1 &
                starts <= nchar(template.df$Sequence)
        if (!all(valid)) {
            stop("'coding.start' must be a position in each template or NA.",
                call. = FALSE)
        }
        template.df$Coding_Start <- as.integer(starts)
    }
    if (!is.null(coding.end)) {
        ends <- per_template(coding.end, "coding.end")
        valid <- is.na(ends) |
            ends %% 1 == 0 & ends >= 1 &
                ends <= nchar(template.df$Sequence)
        if (!all(valid)) {
            stop("'coding.end' must be a position in each template or NA.",
                call. = FALSE)
        }
        template.df$Coding_End <- as.integer(ends)
    }
    if (all(c("Coding_Start", "Coding_End") %in% colnames(template.df))) {
        backwards <- template.df$Coding_End < template.df$Coding_Start
        if (any(backwards, na.rm = TRUE)) {
            ids <- utils::head(template.df$ID[which(backwards)], 10)
            stop("'coding.end' lies before 'coding.start' for templates ",
                paste(ids, collapse = ", "), ".", call. = FALSE)
        }
    }
    if (all(c("Coding_Start", "Reading_Frame") %in% colnames(template.df))) {
        differ <- (template.df$Coding_Start - 1L) %% 3L !=
            template.df$Reading_Frame
        if (any(differ, na.rm = TRUE)) {
            ids <- utils::head(template.df$ID[which(differ)], 10)
            stop("'coding.start' and 'reading.frame' disagree for templates ",
                paste(ids, collapse = ", "), ".", call. = FALSE)
        }
    }
    template.df
}
