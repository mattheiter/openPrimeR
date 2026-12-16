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
get_coverage_matrix <- function(primer.df, template.df, constraints = NULL) {
    if (nrow(primer.df) == 0) {
        return(NULL)
    }
    template.coverage <- get_covered_templates(primer.df, template.df)
    if (any(!constraints %in% "annealing_DeltaG")) {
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
        covered <- covered_indices(primer.df, template.df)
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
get_redundant_cols <- function(cvg.matrix) {
    covered <- cvg.matrix > 0
    total <- sum(rowSums(covered) > 0)
    vapply(seq_len(ncol(covered)), function(x) {
        sum(rowSums(covered[, -x, drop = FALSE]) > 0) == total
    }, logical(1))
}

#' Best Subsets of Columns.
#'
#' For every size from 1 to the number of columns, the columns of a coverage
#' matrix that cover the most rows. This is the code of the design report
#' (\code{design_primers}): exact (complete search) up to 20 columns, otherwise
#' the best found by greedy selection and swaps, marked as not exact. Ties go to
#' the lowest column indices, so that the result is reproducible.
#'
#' @param cvg.matrix Matrix with rows for templates and columns for primers;
#' entries above 0 mean coverage.
#' @param merit One value per column that breaks ties, larger is better.
#' @param exact.limit The largest number of columns that is searched
#' completely.
#' @param timeout Seconds after which the search stops with an error.
#' @return A data frame with \code{size}, \code{covered} and \code{exact} per
#' size, with the list column \code{index} of the columns of each subset.
#' @keywords internal
best_column_subsets <- function(cvg.matrix, merit = NULL,
    exact.limit = 20L, timeout = Inf) {
    cov <- cvg.matrix > 0
    n <- ncol(cov)
    if (n == 0) {
        none <- integer(0)
        empty <- list(size = none, covered = none, exact = logical(0),
            index = I(list()))
        return(as.data.frame(empty))
    }
    columns <- lapply(seq_len(n), function(j) which(cov[, j]))
    if (is.null(merit)) {
        merit <- rep(0, n)
    }
    found <- rcpp_best_subsets(columns, nrow(cov), merit,
        as.integer(exact.limit), timeout)
    out <- data.frame(size = found$size, covered = found$covered,
        exact = found$exact)
    out$index <- lapply(found$members, sort)
    out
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
remove_redundant_cols <- function(selected, cvg.matrix) {
    flags <- get_redundant_cols(cvg.matrix[, selected, drop = FALSE])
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
primer_coverage_for_groups <- function(primer.df, template.df, groups) {
    if (!is.null(groups)) {
        template.df <- template.df[template.df$Group %in% groups, ]
    }
    idx <- covered_indices(primer.df, template.df)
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
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.subsets <- subset_primer_set(primer.df, template.df, k = 3)
subset_primer_set <- function(primer.df, template.df, k = 1, groups = NULL,
    identifier = NULL, cur.results.loc = NULL) {
    if (length(cur.results.loc) != 0) {
        deprecate_v2("The argument 'cur.results.loc'",
            "The subsets are not written to disk; use the result.")
    }
    if (k <= 0) {
        stop("k has to be positive ...")
    }
    if (length(primer.df) == 0 || nrow(primer.df) == 0)  {
        return(NULL)
    }
    if (length(template.df) == 0 || nrow(template.df) == 0) {
        return(NULL)
    }
    # a partner is never part of a subset to choose
    primer.df <- without_partners(primer.df)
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
    p.df <- primer_coverage_for_groups(primer.df, template.df, groups)
    cvg.matrix <- get_coverage_matrix(p.df, template.df)
    out.loc <- NULL
    if (length(cur.results.loc) != 0) {
        out.loc <- cur.results.loc
        if (length(identifier) != 0) {
            out.loc <- file.path(cur.results.loc, identifier)
        }
        dir.create(out.loc, showWarnings = FALSE, recursive = TRUE)
    }
    sizes <- seq_len(100) * k
    sizes <- sizes[sizes <= nrow(primer.df)]
    all.subsets <- best_column_subsets(cvg.matrix)
    top.primers <- lapply(sizes, function(size) {
        best <- all.subsets[all.subsets$size == size, ]
        subset <- p.df[best$index[[1]], ]
        attr(subset, "exact") <- best$exact
        columns <- best$index[[1]]
        hits <- rowSums(cvg.matrix[, columns, drop = FALSE])
        attr(subset, "coverage") <- mean(hits > 0)
        if (length(out.loc) != 0) {
            file <- file.path(out.loc, paste0("subset_k=", size, ".csv"))
            write.csv(subset, file, row.names = FALSE)
        }
        subset
    })
    exact <- vapply(top.primers, function(x) isTRUE(attr(x, "exact")),
        logical(1))
    if (!all(exact)) {
        say("Some subsets are the best found, not proven optimal ",
            "(attribute 'exact').")
    }
    class(top.primers) <- c("PrimerSubsets", "list")
    top.primers
}
