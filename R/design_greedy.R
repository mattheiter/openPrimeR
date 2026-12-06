# Greedy selection of primers on the core (ticket E7-02, roadmap section 4.2).

#' Greedy Selection of Primers
#'
#' Picks, one at a time, the candidate with the largest gain: the weight of its
#' penalty, \code{exp(-lambda * penalty)}, times the sum over the templates it
#' newly covers of \code{1 + beta * q}, with \code{q} the binding quality of the
#' covering event (\code{\link{binding_quality}}). Every pick adds coverage, so
#' the selection ends after at most as many picks as there are templates; a
#' candidate that did not pass the hard gates is never picked. The result is
#' the same for any number of threads.
#'
#' @param covered A list with one integer vector per candidate: the templates
#' it covers, counted from 1.
#' @param templates The number of templates.
#' @param penalty The penalty of each candidate, 0 for none.
#' @param lambda The strictness: 0 selects by coverage only.
#' @param allowed A logical vector, which candidates passed the hard gates;
#' all if \code{NULL}.
#' @param quality \code{NULL}, or a list like \code{covered} with the binding
#' quality of each event; needed if \code{beta} is above 0.
#' @param beta The weight of the binding quality.
#' @param required The share of all templates that is to be covered.
#' @param max.primers The largest number of primers, 0 for no limit.
#' @param exhaustive Evaluate every candidate at every step; for tests.
#' @param timeout Seconds after which the best set so far is returned.
#'
#' @return A list: \code{primer}, the picked candidates in order, with their
#' \code{gain} and \code{new_templates}; \code{stop}, why the selection ended
#' (\code{complete}, \code{target}, \code{max_primers} or \code{interrupted});
#' \code{coverable}, the number of templates some allowed candidate covers;
#' \code{covered}, which templates the set covers; \code{uncovered}, the others;
#' and \code{evaluations}, the gains that were computed exactly.
#' @keywords internal
greedy_select_primers <- function(covered, templates,
    penalty = numeric(length(covered)), lambda = 0, allowed = NULL,
    quality = NULL, beta = 0, required = 1, max.primers = 0,
    exhaustive = FALSE, timeout = Inf) {
    n <- length(covered)
    if (length(penalty) != n) {
        stop("Every candidate needs a penalty.")
    }
    if (is.null(allowed)) {
        allowed <- rep(TRUE, n)
    }
    if (beta > 0 && length(quality) != n) {
        stop("A quality weight needs the quality of each event.")
    }
    order.of <- lapply(covered, order)
    covered <- Map(function(x, o) as.integer(x)[o], covered, order.of)
    if (beta > 0) {
        quality <- Map(function(x, o) as.numeric(x)[o], quality, order.of)
    } else {
        quality <- vector("list", n)
        quality[] <- list(numeric(0))
    }
    found <- rcpp_greedy_select(covered, quality, as.integer(templates),
        exp(-lambda * as.numeric(penalty)), as.logical(allowed), beta,
        required, max.primers, exhaustive, core_threads(), timeout)
    found$uncovered <- which(!found$covered)
    found
}
