# The result of design_primers() as the input of the next steps (ticket
# E11-06): it carries the templates and the settings it was designed with, so
# that check_constraints(result), write_primers(result, "primers.csv") and
# create_report(result, "report.html") need nothing else.

#' @include templates.R
setOldClass(c("DesignResult", "list"))

#' The Parts of a Design Result
#'
#' Functions that take primers, templates and settings accept the result of
#' \code{\link{design_primers}} in place of the primers. The templates and the
#' settings are then those of the design, unless given.
#'
#' @param primers The primers, or a design result.
#' @param templates The templates, or \code{NULL}.
#' @param settings The settings, or \code{NULL}.
#' @return A list with \code{primers}, \code{templates} and \code{settings};
#' the last two are \code{NULL} if neither the arguments nor the result give
#' them.
#' @keywords internal
unpack_design <- function(primers, templates = NULL, settings = NULL) {
    if (inherits(primers, "DesignResult")) {
        if (!is(primers$opti, "Primers")) {
            stop("This design result has no primers: x$opti is empty.",
                call. = FALSE)
        }
        if (is.null(templates)) {
            templates <- primers$templates
        }
        if (is.null(settings)) {
            settings <- primers$settings
        }
        primers <- primers$opti
    }
    list(primers = primers, templates = templates, settings = settings)
}
