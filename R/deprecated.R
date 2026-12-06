# Notices for what changes in openPrimeR 2.

.v2.notice <- "is deprecated and will be removed in openPrimeR 2."

#' Warns About a Deprecated Function, Argument or Setting.
#'
#' @param what Name of what is deprecated.
#' @param instead Sentence naming the alternative.
#' @return Nothing; signals a deprecation warning.
#' @keywords internal
deprecate_v2 <- function(what, instead) {
    .Deprecated(msg = paste(what, .v2.notice, instead), package = "openPrimeR")
}

#' Evaluates Code Without Deprecation Notices.
#'
#' For calls that the package itself makes to deprecated functions.
#'
#' @param expr Expression to evaluate.
#' @return The value of \code{expr}.
#' @keywords internal
without_deprecation <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
        if (grepl(.v2.notice, conditionMessage(w), fixed = TRUE)) {
            invokeRestart("muffleWarning")
        }
    })
}

#' Warns About Deprecated Entries of a Settings File.
#'
#' The files shipped with the package are not reported.
#'
#' @param filename Path of the settings file.
#' @param con.setting The parsed settings, a list of named lists.
#' @return Nothing; signals a deprecation warning.
#' @keywords internal
check_deprecated_settings <- function(filename, con.setting) {
    shipped <- system.file("extdata", "settings", package = "openPrimeR")
    if (normalizePath(dirname(filename)) == normalizePath(shipped)) {
        return(invisible(NULL))
    }
    deprecated <- c("primer_efficiency", "off_primer_efficiency",
        "coverage_model", "off_coverage_model", "hexamer_coverage",
        "primer_specificity", "allowed_other_binding_ratio", "stop_codon",
        "substitution")
    found <- intersect(deprecated, unlist(lapply(con.setting, names)))
    if (length(found) != 0) {
        deprecate_v2(
            paste0("The settings entry ", paste(sQuote(found), collapse = ", ")),
            "See help(\"openPrimeR-deprecated\").")
    }
    invisible(NULL)
}

#' Deprecated Functions, Arguments and Settings.
#'
#' openPrimeR 2 is a rewrite of the computations of the package. The
#' following still works in this version but will be removed.
#'
#' @section Functions:
#' \itemize{
#' \item \code{runTutorial}: use the vignette.
#' \item \code{primer_significance}: no replacement.
#' \item \code{plot_penalty_vs_set_size}, \code{plot_primer_cvg},
#' \code{plot_primer_subsets}, \code{plot_constraint_fulfillment},
#' \code{plot_constraint_deviation} and \code{plot_cvg_constraints}: openPrimeR 2
#' merges these plots into fewer views.
#' }
#'
#' @section Arguments and values:
#' \itemize{
#' \item \code{opti.algo = "ILP"} of \code{design_primers}: use
#' \code{"Greedy"}.
#' \item \code{primer.length} of \code{assign_binding_regions}.
#' \code{optimize.region = TRUE} is an error.
#' \item \code{for.shiny} of \code{check_constraints}.
#' \item \code{frontend} of \code{read_settings}.
#' }
#'
#' @section Settings:
#' \code{primer_efficiency}, \code{off_primer_efficiency},
#' \code{coverage_model}, \code{off_coverage_model},
#' \code{hexamer_coverage}, \code{primer_specificity},
#' \code{allowed_other_binding_ratio}, \code{stop_codon} and
#' \code{substitution}. \code{read_settings} reports them for files other than
#' the ones shipped with the package.
#'
#' @section Changed behaviour:
#' In openPrimeR 2, primers are by default not allowed to change amino acids in
#' expressed regions through mismatches, and constraints are scored instead of
#' being relaxed. Results will therefore differ.
#'
#' @name openPrimeR-deprecated
#' @keywords internal
NULL
