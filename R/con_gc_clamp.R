################
# Constraint: GC clamp
#################

#' GC clamp
#'
#' Determines the number of consecutive G/Cs among the last five bases at the
#' 3' end. For a degenerate primer, this is the longest clamp of its variants
#' if one is longer than 3, and else the shortest.
#'
#' @param y Primer sequences from 5' to 3'.
#'
#' @return The length of the GC clamp.
#' @keywords internal
evaluate.GC.clamp <- function(y) {
    if (length(y) == 0) {
        return(NULL)
    }
    core_string_properties(y)$gc_clamp
}
