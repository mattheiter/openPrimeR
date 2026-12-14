# Saved objects of openPrimeR 1.

#' Columns of a Primers Object that Only Version 1 Used.
#'
#' Results of the coverage model, the efficiency constraints, the specificity
#' and the off-target ratio.
#'
#' @param columns Names of the columns.
#' @return Logical vector, \code{TRUE} for the columns to drop.
#' @keywords internal
removed_primer_columns <- function(columns) {
    grepl(paste0("coverage_model|efficiency|specificity|^Off_|^Basic_Off_"),
        columns)
}

#' Updates Objects Saved with openPrimeR 1.
#'
#' Primers, templates and settings saved with version 1 work as they are. The
#' update removes what version 2 no longer uses, so that the objects match
#' freshly created ones: the columns of coverage models, efficiencies,
#' specificity and off-target ratios of primers, and the removed entries of
#' settings (see \code{help("openPrimeR-deprecated")}). Evaluate the primers
#' again to get results of version 2. Templates need no update and are returned
#' as they are.
#'
#' @param object A \code{Primers}, \code{Templates} or \code{DesignSettings}
#' object.
#' @param ... Not used.
#' @param verbose Not used.
#' @return The updated object.
#' @rdname updateObject
#' @aliases updateObject,Primers-method updateObject,Templates-method
#' updateObject,DesignSettings-method
#' @importFrom BiocGenerics updateObject
#' @exportMethod updateObject
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- updateObject(primer.df)
#' settings <- updateObject(settings)
setMethod("updateObject", "Primers", function(object, ..., verbose = FALSE) {
    drop <- removed_primer_columns(names(object))
    if (any(drop)) {
        object <- object[, !drop, drop = FALSE]
    }
    object
})

#' @rdname updateObject
setMethod("updateObject", "Templates", function(object, ..., verbose = FALSE) {
    object
})

#' @rdname updateObject
setMethod("updateObject", "DesignSettings",
    function(object, ..., verbose = FALSE) {
        object@Input_Constraints <- add_new_options(object@Input_Constraints)
        object@Input_Constraint_Boundaries <-
            add_new_options(object@Input_Constraint_Boundaries)
        object@Coverage_Constraints <-
            add_new_options(object@Coverage_Constraints)
        object@constraint_settings <-
            add_new_options(object@constraint_settings)
        validObject(object)
        object
    }
)
