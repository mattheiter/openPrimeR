# Selection of primer subsets and removal of redundant primers (E7-10). The
# integer linear programs of version 1 are replaced by an exact search that
# stops after a fixed number of nodes, and by a greedy search with swaps.

#' Coverage Matrix
#'
#' Constructs a coverage matrix where rows indicate templates and columns
#' indicate primers.
#'
#' Entry (i,j) in the matrix is equal to 1 if primer j covers template i and
#' otherwise 0.
#'
#' @param primer.df Primer data frame.
#' @param template.df Template data frame.
#' @param constraints A character vector of coverage constraints
#' to be used as entries for the coverage matrix instead of the 0/1 encoding.
#' At its default setting (\code{NULL}), the 0/1 encoding is used.
#' @return The binary coverage matrix.
#' @keywords internal
get.coverage.matrix <- function(primer.df, template.df, constraints = NULL) {
    if (nrow(primer.df) == 0) {
        return(NULL)
    }
    template.coverage <- get.covered.templates(primer.df, template.df)
    if (any(!constraints %in% c("primer_efficiency", "annealing_DeltaG"))) {
        stop("Incorrect coverage constraint: ", constraints)
    }
    if (length(constraints) > 1) {
        warning("Only one constraint possible at a time. ",
            "Selecting the first one.")
        constraints <- constraints[1]
    }
    n.templates <- nrow(template.df)
    n.primers <- nrow(primer.df)
    if (length(constraints) == 0) {
        cvg <- matrix(0, nrow = n.templates, ncol = n.primers)
    } else {
        # NA identifies templates that are not covered
        cvg <- matrix(NA, nrow = n.templates, ncol = n.primers)
        covered <- covered.seqs.to.idx(primer.df$Covered_Seqs, template.df)
        values <- lapply(strsplit(primer.df[, constraints], split = ","),
            as.numeric)
    }
    for (i in seq_along(template.coverage)) {
        primer.idx <- template.coverage[[i]]
        if (length(constraints) == 0) {
            cvg[i, primer.idx] <- 1
            next
        }
        position <- sapply(covered[primer.idx], function(x) which(i == x))
        if (length(position) > 0) {
            picked <- sapply(seq_along(primer.idx), function(x) {
                round(as.numeric(values[primer.idx][[x]][position[x]]), 3)
            })
            cvg[i, primer.idx] <- picked
        }
    }
    rownames(cvg) <- template.df$ID
    colnames(cvg) <- primer.df$ID
    cvg
}

#' Identifies primers that are redundant.
#'
#' Redundant primers do not reduce the coverage when removed.
#'
#' @param cvg.matrix Binary matrix of coverage events.
#' @return TRUE for redundant primers, FALSE otherwise.
#' @keywords internal
get.redundant.cols <- function(cvg.matrix) {
    covered <- cvg.matrix > 0
    total <- sum(rowSums(covered) > 0)
    vapply(seq_len(ncol(covered)), function(x) {
        sum(rowSums(covered[, -x, drop = FALSE]) > 0) == total
    }, logical(1))
}

#' Best Subset of Columns.
#'
#' Chooses \code{k} columns of a coverage matrix that cover the most rows.
#'
#' A greedy start is improved by swaps, then an exact branch and bound search
#' runs for at most \code{max.nodes} nodes. If it finishes, the result is
#' optimal. Ties go to the lowest column indices, so that the result is
#' reproducible.
#'
#' @param cvg.matrix Matrix with rows for templates and columns for primers;
#' entries above 0 mean coverage.
#' @param k Number of columns to choose.
#' @param max.nodes Limit of the nodes of the exact search.
#' @return A list with the selected column indices \code{index}, the number of
#' covered rows \code{covered} and \code{exact}, whether the search proved
#' optimality.
#' @keywords internal
best_column_subset <- function(cvg.matrix, k, max.nodes = 20000) {
    cov <- cvg.matrix > 0
    n <- ncol(cov)
    k <- min(k, n)
    if (k <= 0 || n == 0) {
        return(list(index = integer(0), covered = 0L, exact = TRUE))
    }
    # greedy start
    sel <- integer(0)
    covered <- rep(FALSE, nrow(cov))
    for (step in seq_len(k)) {
        gain <- colSums(cov[!covered, , drop = FALSE])
        gain[sel] <- -1
        best <- which.max(gain)
        sel <- c(sel, best)
        covered <- covered | cov[, best]
    }
    best.value <- sum(covered)
    # swaps while they improve
    improved <- TRUE
    while (improved) {
        improved <- FALSE
        for (i in seq_along(sel)) {
            others <- sel[-i]
            base <- rowSums(cov[, others, drop = FALSE]) > 0
            gains <- colSums(cov[!base, , drop = FALSE])
            gains[others] <- -1
            cand <- which.max(gains)
            if (sum(base) + gains[cand] > best.value) {
                sel[i] <- cand
                best.value <- sum(base) + gains[cand]
                improved <- TRUE
            }
        }
    }
    best.sel <- sort(sel)
    # exact branch and bound: include or exclude the column of largest gain
    state <- new.env()
    state$nodes <- 0L
    state$complete <- TRUE
    state$value <- best.value
    state$sel <- best.sel
    search <- function(chosen, available, covered) {
        if (state$nodes >= max.nodes) {
            state$complete <- FALSE
            return(invisible())
        }
        state$nodes <- state$nodes + 1L
        need <- k - length(chosen)
        have <- sum(covered)
        if (need == 0 || length(available) == 0) {
            if (have > state$value) {
                state$value <- have
                state$sel <- sort(chosen)
            }
            return(invisible())
        }
        gain <- colSums(cov[!covered, available, drop = FALSE])
        top <- sort(gain, decreasing = TRUE)[seq_len(min(need, length(gain)))]
        if (have + sum(top) <= state$value) {
            return(invisible())
        }
        pick <- which.max(gain)
        column <- available[pick]
        search(c(chosen, column), available[-pick], covered | cov[, column])
        search(chosen, available[-pick], covered)
    }
    search(integer(0), seq_len(n), rep(FALSE, nrow(cov)))
    list(index = state$sel, covered = as.integer(state$value),
        exact = state$complete)
}

#' Smallest Set of Columns that Keeps the Coverage.
#'
#' A greedy cover followed by removal of columns that are not needed.
#'
#' @param cvg.matrix Matrix with rows for templates and columns for primers.
#' @return Indices of the columns that cover every row that any column covers.
#' @keywords internal
smallest_cover <- function(cvg.matrix) {
    cov <- cvg.matrix > 0
    target <- rowSums(cov) > 0
    covered <- rep(FALSE, nrow(cov))
    sel <- integer(0)
    while (!all(covered[target])) {
        gain <- colSums(cov[!covered, , drop = FALSE])
        gain[sel] <- -1
        best <- which.max(gain)
        sel <- c(sel, best)
        covered <- covered | cov[, best]
    }
    for (column in rev(sel)) {
        rest <- setdiff(sel, column)
        if (length(rest) == 0) {
            next
        }
        still <- rowSums(cov[, rest, drop = FALSE]) > 0
        if (all(still[target])) {
            sel <- rest
        }
    }
    sort(sel)
}

#' Removal of Redundant Primers.
#'
#' Removes redundant primers from a solution without losing coverage.
#'
#' @param selected Indices of primers that are selected.
#' @param cvg.matrix Binary matrix of coverage events.
#' @return Updated indices of selected primers such that primers with
#' redundant coverage are removed.
#' @keywords internal
remove.redundant.cols <- function(selected, cvg.matrix) {
    flags <- get.redundant.cols(cvg.matrix[, selected, drop = FALSE])
    redundant <- selected[flags]
    needed <- setdiff(selected, redundant)
    if (length(redundant) == 0) {
        return(selected)
    }
    # templates that only the redundant primers cover
    by.rest <- rep(FALSE, nrow(cvg.matrix))
    if (length(needed) > 0) {
        by.rest <- rowSums(cvg.matrix[, needed, drop = FALSE] > 0) > 0
    }
    by.redundant <- rowSums(cvg.matrix[, redundant, drop = FALSE] > 0) > 0
    uncovered <- which(!by.rest & by.redundant)
    if (length(uncovered) == 0) {
        return(needed)
    }
    keep <- smallest_cover(cvg.matrix[uncovered, redundant, drop = FALSE])
    sort(c(needed, redundant[keep]))
}

#' Determination of Primer Coverage for Groups.
#'
#' Modifies a primer data frame to retain only coverage events
#' relating to the selected groups of templates.
#'
#' @param primer.df Primer data frame.
#' @param template.df Template data frame.
#' @param groups Template groups for which coverage should be determined.
#' @return \code{primer.df} with coverage considered only for \code{groups}.
#' @keywords internal
primer.coverage.for.groups <- function(primer.df, template.df, groups) {
    if (!is.null(groups)) {
        template.df <- template.df[template.df$Group %in% groups, ]
    }
    idx <- covered.seqs.to.idx(primer.df$Covered_Seqs, template.df)
    idx <- lapply(idx, function(x) x[!is.na(x)])
    counts <- vapply(idx, length, integer(1))
    names(counts) <- seq_len(nrow(primer.df))
    primer.df$primer_coverage <- counts
    primer.df$Covered_Seqs <- vapply(idx, function(x) {
        paste(template.df$Identifier[x], collapse = ",")
    }, character(1))
    primer.df$Coverage_Ratio <- counts / nrow(template.df)
    # fields that were not updated are removed; re-evaluate for others
    keep <- c("Forward", "Reverse", "ID", "Identifier", "primer_length_fw",
        "primer_length_rev", "Run", "primer_coverage", "Coverage_Ratio",
        "Covered_Seqs", "Direction")
    primer.df[, colnames(primer.df) %in% keep]
}

#' @rdname PrimerEval
#' @name PrimerEval
#' @details
#' \code{subset_primer_set} determines subsets of the input primer set that
#' cover as many templates as possible, for the sizes \code{k}, \code{2k}, ...
#' The search is exact where it is cheap; otherwise the best subset found is
#' returned, marked by the attribute \code{exact} being \code{FALSE}.
#' Since the quality of the primers (in terms of properties) is not taken into
#' account when creating the subsets, this method should only be used
#' for primer sets that are already of high quality.
#'
#' @return \code{subset_primer_set} returns a list with optimal primer subsets,
#' each of class \code{Primers}.
#' @export
#' @examples
#'
#' # Determine optimal primer subsets
#' data(Ippolito)
#' primer.subsets <- subset_primer_set(primer.df, template.df, k = 3)
subset_primer_set <- function(primer.df, template.df, k = 1, groups = NULL,
    identifier = NULL, cur.results.loc = NULL) {
    if (k <= 0) {
        stop("k has to be positive ...")
    }
    if (length(primer.df) == 0 || nrow(primer.df) == 0)  {
        return(NULL)
    }
    if (length(template.df) == 0 || nrow(template.df) == 0) {
        return(NULL)
    }
    if (k > nrow(primer.df)) {
        stop("k shouldn't exceed size of primer set")
    }
    if (!is(primer.df, "Primers")) {
        stop("Please supply a valid primer data frame.")
    }
    if (!"primer_coverage" %in% colnames(primer.df)) {
        return(NULL)
    }
    if (!is(template.df, "Templates")) {
        stop("Please provide a valid template data frame.")
    }
    # primers of both directions are subsetted as pairs
    has.fw <- primer.df$Forward != ""
    has.rev <- primer.df$Reverse != ""
    if (any(has.fw) && any(has.rev)) {
        primer.df <- pair_primers(primer.df, template.df)
    }
    p.df <- primer.coverage.for.groups(primer.df, template.df, groups)
    cvg.matrix <- get.coverage.matrix(p.df, template.df)
    out.loc <- NULL
    if (length(cur.results.loc) != 0) {
        out.loc <- file.path(cur.results.loc, identifier)
        dir.create(out.loc, showWarnings = FALSE, recursive = TRUE)
    }
    sizes <- seq_len(100) * k
    sizes <- sizes[sizes <= nrow(primer.df)]
    top.primers <- lapply(sizes, function(size) {
        best <- best_column_subset(cvg.matrix, size)
        subset <- p.df[best$index, ]
        attr(subset, "exact") <- best$exact
        if (length(out.loc) != 0) {
            file <- file.path(out.loc, paste0("subset_k=", size, ".csv"))
            write.csv(subset, file, row.names = FALSE)
        }
        subset
    })
    exact <- vapply(top.primers, function(x) isTRUE(attr(x, "exact")),
        logical(1))
    if (!all(exact)) {
        message("Some subsets are the best found, not proven optimal ",
            "(attribute 'exact').")
    }
    top.primers
}
