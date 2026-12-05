###################
# Number of repeats
###################
#' Number of Repeats
#'
#' Computes the number of dinucleotide repeats in the input sequences.
#'
#' @param x Input sequence strings.
#' @return The maximal number of dinucleotide repeats in \code{x}.
#' @keywords internal
nbr.of.repeats <- function(x) {
    # e.g. AT AT AT AT (4 repeats)
    if (length(x) == 0 || !is(x, "character")) {
        return(NULL)
    }
    core_string_properties(x)$repeats
}
