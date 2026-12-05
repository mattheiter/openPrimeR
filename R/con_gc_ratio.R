#########
# Constraint: GC ratio
#########

#' GC ratio
#'
#' Computes the ratio of G/Cs in a sequence.
#'
#' In case of ambiguities, the mean GC ratio of all possible sequences is
#' computed.
#'
#' @param x Input sequences.
#' @return The fraction of G/Cs in \code{x}.
#' @keywords internal
compute.gc.ratio <- function(x) {
    if (length(x) == 0) {
        return(numeric(0))
    }
    core_string_properties(x)$gc_ratio
}
