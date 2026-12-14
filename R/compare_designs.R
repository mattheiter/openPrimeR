#' Compare Designs
#'
#' Brings the results of \code{\link{design_primers}} that were made under
#' different conditions, for the same templates, into the form that the
#' comparison functions of the package take. Every design is named, and is
#' checked against its own settings, since what counts as coverage depends on
#' them (the annealing temperature and \code{min_bound}).
#'
#' @param designs A named list of results of \code{\link{design_primers}}. The
#' names label the designs in the table and the plots.
#' @param templates The \code{Templates} that all designs were made for.
#' @param settings The settings of the designs: one \code{DesignSettings}
#' object for all, or a list with one for each design.
#' @return An object of class \code{design_comparison}: a list with the
#' \code{table} of \code{\link{get_comparison_table}}, the \code{overview} (one
#' row per design: primers, templates covered, the strong and medium binders at
#' the annealing temperature and the score), the checked \code{primers} and the
#' \code{templates} (lists with one element per design). Pass the last two to
#' \code{\link{plot_cvg_vs_set_size}} and
#' \code{\link{plot_constraint_fulfillment}}.
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' templates <- template.df[1:20, ]
#' strict <- settings
#' conOptions(strict)$min_bound <- 0.8
#' designs <- list(default = design_primers(templates, "fw", settings),
#'     strict = design_primers(templates, "fw", strict))
#' comparison <- compare_designs(designs, templates,
#'     list(settings, strict))
#' comparison$overview
compare_designs <- function(designs, templates, settings = NULL) {
    settings <- if (is.list(settings) && !is(settings, "DesignSettings")) {
        lapply(settings, use_settings)
    } else {
        use_settings(settings)
    }
    named <- is.list(designs) && length(designs) > 0 &&
        !is.null(names(designs)) && all(nzchar(names(designs))) &&
        !anyDuplicated(names(designs))
    if (!named) {
        stop("'designs' must be a named list of results of design_primers(), ",
            "with a different name for each.", call. = FALSE)
    }
    if (!is(templates, "Templates")) {
        stop("'templates' must be the templates of the designs.", call. = FALSE)
    }
    if (is(settings, "DesignSettings")) {
        settings <- rep(list(settings), length(designs))
    }
    if (length(settings) != length(designs)) {
        stop("Give one settings object, or one for each design.",
            call. = FALSE)
    }
    primers <- Map(function(design, name, one) {
        if (!is.list(design) || !is(design$opti, "Primers")) {
            stop("'", name, "' is not a result of design_primers().",
                call. = FALSE)
        }
        set <- design$opti
        set$Run <- name
        active <- names(constraints(one))
        checked <- suppressMessages(suppressWarnings(check_constraints(
            set, templates, one,
            active.constraints = active)))
        checked
    }, designs, names(designs), settings)
    names(primers) <- names(designs)
    sets <- rep(list(templates), length(designs))
    names(sets) <- names(designs)
    strong <- function(design, part) {
        classes <- design$report$binding$annealing
        if (is.null(classes)) NA_integer_ else classes[[part]]
    }
    overview <- data.frame(
        design = names(designs),
        primers = vapply(designs, function(d) nrow(d$opti), numeric(1)),
        covered = vapply(primers, function(p) {
            sum(template_coverage(p)$covered)
        }, numeric(1)),
        templates = nrow(templates),
        strong = vapply(designs, strong, numeric(1), part = "strong"),
        medium = vapply(designs, strong, numeric(1), part = "medium"),
        score = vapply(designs, function(d) {
            if (is.null(d$score)) NA_real_ else round(d$score$score, 1)
        }, numeric(1)),
        row.names = NULL, stringsAsFactors = FALSE
    )
    structure(list(
        table = get_comparison_table(sets, primers), overview = overview,
        primers = primers, templates = sets
    ), class = "design_comparison")
}

#' @export
print.design_comparison <- function(x, ...) {
    cat("Comparison of", nrow(x$overview), "designs\n")
    print(x$overview, row.names = FALSE)
    invisible(x)
}
