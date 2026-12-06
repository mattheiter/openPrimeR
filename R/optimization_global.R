penalize_primer <- function(deviations, alpha = 0.5) {
    # alpha: tuning parameter for penalizing maximum deviation
    if (!is.numeric(alpha) || alpha <0 || alpha > 1) {
        stop("Please provide a numeric in the interval [0,1] for 'alpha'.")
    }
    abs.dev <- abs(deviations)
    max.idx <- which.max(abs.dev)
    # minimal penalty is 0. 
    score <- (alpha * abs.dev[max.idx]) + (1 - alpha) * sum(abs.dev)
    return(score)
}
#' @rdname Scoring
#' @name Scoring
#' @details
#' \code{score_primers} determines the penalty of a primer in the following way.
#' Let \code{d} be a vector indicating the absolute deviations from 
#' individual constraints and let \code{p} be the scalar penalty that
#' is assigned to a primer. We define
#' \deqn{p = \alpha \cdot \max_i d_i + \sum_i (1 - \alpha) \cdot d_i}
#' such that for large values of \code{alpha} the maximal deviation 
#' dominates giving rise to a local penalty (reflecting the largest
#' absolute deviation) and for small \code{alpha} the total deviation
#' dominates giving rise to a global penalty 
#' (reflecting the sum of constraint deviations). 
#' When \code{alpha} is 1 only the most extreme absolute deviation is
#' considered and when \code{alpha} is 0 the sum of all absolute 
#' deviations is computed.
#'
#' In version 2 the deviations are measured in units of a tolerance: the
#' distance between a constraint and its limit, or a fixed value where they are
#' equal. A degenerate primer is judged on its worst variant, and degeneracy in
#' the last 3 bases and N positions add a deviation each. A primer with a
#' forward and a reverse sequence has the larger penalty of the two.
#'
#' @return \code{score_primers} returns a data frame containing
#' scores for individual primers: the \code{Penalty}, the summed
#' \code{Deviation} and a column with the deviation of each scored property.
#' @export
#' @examples
#'
#' # Score the primers
#' data(Ippolito)
#' primer.scores <- score_primers(primer.df, settings)
score_primers <- function(primer.df, settings, active.constraints = names(constraints(settings)), alpha = 0.5) {
    if (!is(primer.df, "Primers")) {
        stop("Please input a 'Primers' object as 'primer.df'.")
    }
    active <- intersect(active.constraints, names(penalty_properties))
    worst <- NULL
    for (column in c("Forward", "Reverse")) {
        sequences <- as.character(primer.df[[column]])
        if (length(sequences) == 0) {
            next
        }
        d <- primer_deviations(sequences, settings, active)
        d[sequences == "" | is.na(sequences), ] <- 0
        worst <- if (is.null(worst)) d else pmax(worst, d)
    }
    if (is.null(worst)) {
        worst <- matrix(0, 0, 0)
    }
    penalty <- penalty_from_deviations(worst, alpha)
    data.frame(ID = primer.df$ID, Penalty = penalty,
        Deviation = rowSums(worst), worst, check.names = FALSE,
        stringsAsFactors = FALSE)
}
