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
    shared <- share_templates(primers, templates)
    primers <- shared$primers
    templates <- shared$templates
    list(primers = primers, templates = templates, settings = settings)
}

#' Several Primer Sets on the Same Templates
#'
#' A comparison of primer sets takes one \code{Templates} object for a list of
#' \code{Primers} objects (ticket E11-10). The templates are repeated for each
#' set. The names of the list label the sets (the \code{Run} of the primers is
#' used without names), and the plots label the templates of a set by the same
#' run.
#'
#' @param primers A list of \code{Primers} objects, or anything else, which is
#' returned unchanged.
#' @param templates One \code{Templates} object, or anything else, which is
#' returned unchanged.
#' @param label.templates Whether the templates of a set get the label of the
#' set as their \code{Run}.
#' @return A list with \code{primers} and \code{templates}.
#' @keywords internal
share_templates <- function(primers, templates, label.templates = TRUE) {
    is_set_list <- function(x, class) {
        is.list(x) && !is(x, "data.frame") && length(x) != 0 &&
            all(vapply(x, is, logical(1), class))
    }
    if (!is_set_list(primers, "Primers") || !is(templates, "Templates")) {
        return(list(primers = primers, templates = templates))
    }
    labels <- vapply(primers, function(set) {
        paste(unique(set$Run), collapse = ",")
    }, character(1))
    if (!is.null(names(primers))) {
        given <- names(primers)
        named <- !is.na(given) & given != ""
        labels[named] <- given[named]
    }
    labels <- make.unique(labels, sep = "-")
    names(primers) <- labels
    for (i in seq_along(primers)) {
        if (nrow(primers[[i]]) != 0) {
            primers[[i]]$Run <- labels[i]
        }
    }
    templates <- lapply(labels, function(label) {
        if (label.templates) {
            templates$Run <- label
        }
        templates
    })
    names(templates) <- labels
    list(primers = primers, templates = templates)
}
