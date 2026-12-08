# R side of the native candidate enumeration (src/core/candidates.cpp).
# Internal functions only; get_initial_primers uses them (ticket E6-08).

# Whether the binding regions of one direction are anchored (the primer starts
# at the first base of the region, in the orientation of the primer), per
# template. Templates without the column have windows.
anchored_templates <- function(template.df, direction) {
    column <- paste0("Anchored_", direction)
    flags <- template.df[[column]]
    if (is.null(flags)) {
        return(rep(FALSE, nrow(template.df)))
    }
    flags <- as.logical(flags)
    flags[is.na(flags)] <- FALSE
    flags
}

# Candidates in anchored regions: a window of every length that starts at the
# anchor. One call of the core per length, because a window of a given length
# may start at any position of the region, but an anchored one at the first.
anchored_runs <- function(first, size, lengths, call) {
    runs <- lapply(seq(lengths[1], lengths[2]), function(len) {
        call(as.integer(first - 1L), as.integer(pmin(size, first - 1L + len)),
            as.integer(len), as.integer(len))
    })
    runs
}

check_anchoring <- function(anchored) {
    if (any(anchored) && !all(anchored)) {
        stop("Some templates have an anchored binding region and some a ",
            "window in the same direction. Use one kind per direction.",
            call. = FALSE)
    }
    all(anchored) && length(anchored) > 0
}

#' Candidate primers of the templates
#'
#' Enumerates the distinct windows of the allowed binding regions at the
#' allowed lengths on the core. Templates are oriented first: the reverse
#' direction is enumerated on the reverse complements, with the regions
#' mirrored, so that both directions take the same path.
#'
#' IUPAC codes of the templates stay in the candidates. A window with a
#' degeneracy above \code{max.degen} gives no candidate.
#'
#' @param template.df A \code{Templates} object with allowed regions.
#' @param direction \code{"fw"} or \code{"rev"}.
#' @param primer.lengths The smallest and the largest primer length.
#' @param allowed.region.definition \code{"within"}: the primer lies in the
#' allowed region; \code{"any"}: it shares at least one base with it.
#' @param max.degen The largest degeneracy of a candidate.
#' @param limits Optional list of intervals \code{c(min, max)} (\code{NA} for no
#' limit) named \code{gc_ratio}, \code{gc_clamp}, \code{runs} or
#' \code{repeats}, applied once to every distinct candidate.
#' @param timeout Time limit in seconds.
#'
#' @return A data frame with the candidates in the order of their first
#' occurrence: \code{Sequence}, \code{Template} (row of the first template),
#' \code{Position} (start on the oriented template, counted from 1) and
#' \code{Templates} (in how many templates the sequence occurs). The attributes
#' \code{windows} and \code{distinct} count the windows seen and the distinct
#' candidates before \code{limits}.
#' @keywords internal
enumerate_candidates <- function(
    template.df, direction = c("fw", "rev"), primer.lengths = c(18, 25),
    allowed.region.definition = c("within", "any"), max.degen = 16,
    limits = NULL, timeout = Inf) {
    direction <- match.arg(direction)
    rule <- match.arg(allowed.region.definition)
    if (!methods::is(template.df, "Templates")) {
        stop("Please supply a valid template data frame.")
    }
    bad.lengths <- length(primer.lengths) != 2 || anyNA(primer.lengths)
    if (!bad.lengths) {
        bad.lengths <- primer.lengths[1] < 1 ||
            primer.lengths[2] < primer.lengths[1]
    }
    if (bad.lengths) {
        stop("The primer lengths are an interval of positive numbers.")
    }
    if (!is.numeric(max.degen) || length(max.degen) != 1 || max.degen < 1) {
        stop("The maximal degeneracy has to be at least 1.")
    }
    sequences <- as.character(template.df$Sequence)
    size <- nchar(sequences)
    if (direction == "fw") {
        first <- template.df$Allowed_Start_fw
        last <- template.df$Allowed_End_fw
    } else {
        sequences <- core_reverse_complement(sequences)
        first <- size - template.df$Allowed_End_rev + 1
        last <- size - template.df$Allowed_Start_rev + 1
    }
    # no region: the whole template
    first[is.na(first)] <- 1
    last[is.na(last)] <- size[is.na(last)]
    names(sequences) <- NULL
    bounds <- c(gc_ratio = 1, gc_clamp = 2, runs = 3, repeats = 4)
    values <- rep(NA_real_, 8)
    for (name in names(limits)) {
        if (!name %in% names(bounds) || length(limits[[name]]) != 2) {
            stop("limits: '", name, "' is not an interval of a known property.")
        }
        values[(bounds[[name]] - 1) * 2 + 1:2] <- as.numeric(limits[[name]])
    }
    pinned <- check_anchoring(anchored_templates(template.df, direction))
    call <- function(begin, end, shortest, longest) {
        rcpp_enumerate_candidates(
            sequences, begin, end, as.integer(shortest),
            as.integer(longest), rule == "any", as.numeric(max.degen), values,
            core_threads(), as.numeric(timeout)
        )
    }
    if (pinned) {
        runs <- anchored_runs(first, size, primer.lengths, call)
        result <- list(
            sequence = unlist(lapply(runs, `[[`, "sequence")),
            template = unlist(lapply(runs, `[[`, "template")),
            position = unlist(lapply(runs, `[[`, "position")),
            template_count = unlist(lapply(runs, `[[`, "template_count")),
            windows = sum(vapply(runs, function(r) sum(r$windows), 0)),
            distinct = sum(vapply(runs, function(r) sum(r$distinct), 0))
        )
    } else {
        result <- call(as.integer(first - 1), as.integer(last),
            primer.lengths[1], primer.lengths[2])
    }
    out <- data.frame(
        Sequence = result$sequence, Template = result$template,
        Position = result$position, Templates = result$template_count,
        stringsAsFactors = FALSE
    )
    attr(out, "windows") <- result$windows
    attr(out, "distinct") <- result$distinct
    out
}

#' Initial candidates: windows and merged consensus candidates
#'
#' The distinct windows of the allowed binding regions (see
#' \code{enumerate_candidates}) and the consensus candidates that merge
#' similar windows (ticket E6-08). Per primer length, windows within
#' \code{mismatches} mismatches form leader clusters; the consensus of a
#' cluster has every base with a share of at least 10 percent of the
#' templates of the cluster at its position, no degeneracy at the last base and
#' at most \code{max.degen} variants. A consensus is kept only if it covers more
#' templates than the window that leads its cluster, with the same mismatches
#' and the last base required to match.
#'
#' @param template.df A \code{Templates} object with allowed regions.
#' @param direction \code{"fw"} or \code{"rev"}.
#' @param primer.lengths The smallest and the largest primer length.
#' @param allowed.region.definition \code{"within"} or \code{"any"}.
#' @param max.degen The largest degeneracy of a candidate.
#' @param mismatches Mismatches of the clustering; \code{-1} gives the windows
#' only.
#' @param timeout Time limit in seconds.
#' @return A data frame in the order windows first, then merged candidates:
#' \code{Sequence}, \code{Template} and \code{Position} of the first
#' occurrence (of the leading window for merged ones), \code{Templates} (the
#' templates with the window, the templates covered by a merged candidate),
#' \code{Kind} (\code{"window"} or \code{"merged"}) and \code{Members}
#' (windows in the cluster, 1 for a window). A merged candidate whose sequence
#' is a window is not repeated.
#' @keywords internal
initial_candidates <- function(
    template.df, direction = c("fw", "rev"), primer.lengths = c(18, 25),
    allowed.region.definition = c("within", "any"), max.degen = 16,
    mismatches = 2, timeout = Inf) {
    direction <- match.arg(direction)
    rule <- match.arg(allowed.region.definition)
    if (!methods::is(template.df, "Templates")) {
        stop("Please supply a valid template data frame.")
    }
    sequences <- as.character(template.df$Sequence)
    size <- nchar(sequences)
    if (direction == "fw") {
        first <- template.df$Allowed_Start_fw
        last <- template.df$Allowed_End_fw
    } else {
        sequences <- core_reverse_complement(sequences)
        first <- size - template.df$Allowed_End_rev + 1
        last <- size - template.df$Allowed_Start_rev + 1
    }
    first[is.na(first)] <- 1
    last[is.na(last)] <- size[is.na(last)]
    names(sequences) <- NULL
    pinned <- check_anchoring(anchored_templates(template.df, direction))
    call <- function(begin, end, shortest, longest) {
        rcpp_initial_candidates(
            sequences, begin, end, as.integer(shortest),
            as.integer(longest), rule == "any", as.numeric(max.degen),
            as.integer(mismatches), 0.1, 1L, core_threads(), as.numeric(timeout)
        )
    }
    if (pinned) {
        runs <- anchored_runs(first, size, primer.lengths, call)
        join <- function(part) {
            fields <- names(runs[[1]][[part]])
            stats::setNames(lapply(fields, function(f) {
                unlist(lapply(runs, function(r) r[[part]][[f]]))
            }), fields)
        }
        result <- list(windows = join("windows"), merged = join("merged"))
    } else {
        result <- call(as.integer(first - 1), as.integer(last),
            primer.lengths[1], primer.lengths[2])
    }
    windows <- data.frame(
        Sequence = result$windows$sequence,
        Template = result$windows$template,
        Position = result$windows$position,
        Templates = result$windows$template_count,
        Kind = rep("window", length(result$windows$sequence)),
        Members = rep(1L, length(result$windows$sequence)),
        stringsAsFactors = FALSE
    )
    merged <- data.frame(
        Sequence = result$merged$sequence,
        Template = result$merged$template,
        Position = result$merged$position,
        Templates = result$merged$covered,
        Kind = rep("merged", length(result$merged$sequence)),
        Members = result$merged$members,
        stringsAsFactors = FALSE
    )
    merged <- merged[!merged$Sequence %in% windows$Sequence, , drop = FALSE]
    merged <- merged[!duplicated(merged$Sequence), , drop = FALSE]
    out <- rbind(windows, merged)
    rownames(out) <- NULL
    out
}
