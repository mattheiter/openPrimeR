# Templates without a binding region (ticket E11-01): read_templates() sets no
# region, because where primers bind follows from what is to be expressed. A
# design without a region stops; an evaluation takes the whole template.

# the directions, as words for messages
direction_words <- c(fw = "forward", rev = "reverse")

#' Binding Regions That Are Not Set
#'
#' A direction has no binding region if no template has one. Templates without a
#' region in a direction that is set for others keep that meaning (no primer is
#' designed for them and nothing covers them).
#'
#' @param template.df A \code{Templates} object.
#' @param directions \code{"fw"}, \code{"rev"} or both.
#' @return \code{unset_directions}: the directions without any region.
#' @keywords internal
unset_directions <- function(template.df, directions = c("fw", "rev")) {
    if (nrow(template.df) == 0) {
        return(character(0))
    }
    unset <- vapply(directions, function(direction) {
        start <- template.df[[paste0("Allowed_Start_", direction)]]
        end <- template.df[[paste0("Allowed_End_", direction)]]
        is.null(start) || is.null(end) || all(is.na(start) | is.na(end))
    }, logical(1))
    directions[unset]
}

#' @rdname unset_directions
#' @return \code{clear_regions}: the templates without a region in
#' \code{directions}.
#' @keywords internal
clear_regions <- function(template.df, directions) {
    for (direction in directions) {
        pattern <- paste0("^Allowed_.*", direction)
        for (column in grep(pattern, names(template.df), value = TRUE)) {
            text <- is.character(template.df[[column]])
            template.df[[column]] <- rep(if (text) "" else NA_real_,
                nrow(template.df))
        }
    }
    template.df
}

#' @rdname unset_directions
#' @return \code{whole_regions}: the templates with the whole template as the
#' region of each direction that is not set.
#' @keywords internal
whole_regions <- function(template.df, directions = c("fw", "rev")) {
    sequence <- as.character(template.df$Sequence)
    size <- nchar(sequence)
    input <- template.df$InputSequence
    aligned <- if (is.null(input)) size else nchar(as.character(input))
    for (direction in unset_directions(template.df, directions)) {
        name <- function(what, ending = "") {
            paste0("Allowed_", what, "_", direction, ending)
        }
        template.df[[paste0("Allowed_", direction)]] <- sequence
        for (ending in c("", "_initial")) {
            template.df[[name("Start", ending)]] <- rep(1, length(size))
            template.df[[name("End", ending)]] <- as.numeric(size)
            if (name("Start", paste0(ending, "_ali")) %in% names(template.df)) {
                template.df[[name("Start", paste0(ending, "_ali"))]] <-
                    rep(1, length(size))
                template.df[[name("End", paste0(ending, "_ali"))]] <-
                    as.numeric(aligned)
            }
        }
    }
    template.df
}

#' @rdname unset_directions
#' @param primers The primers to evaluate.
#' @return \code{evaluation_regions}: the templates for an evaluation, where a
#' region that is not set is the whole template, with a warning for the
#' directions of the primers.
#' @keywords internal
evaluation_regions <- function(template.df, primers) {
    mode <- get_analysis_mode(primers)
    used <- if (is.null(mode) || mode == "both") c("fw", "rev") else mode
    unset <- unset_directions(template.df, used)
    if (length(unset) > 0 && nrow(primers) > 0) {
        words <- paste(direction_words[unset], collapse = " and ")
        warning("No binding region is set for ", words, " primers: the whole ",
            "template is taken as the binding region. Set the region with ",
            "assign_binding_regions() to count only the sites inside it.",
            call. = FALSE)
    }
    whole_regions(template.df)
}

#' @rdname unset_directions
#' @param mode \code{"fw"}, \code{"rev"} or \code{"both"}, the directions to
#' design.
#' @return \code{require_regions}: the templates for a design. Stops if a
#' direction to design has no region.
#' @keywords internal
require_regions <- function(template.df, mode) {
    used <- if (mode == "both") c("fw", "rev") else mode
    unset <- unset_directions(template.df, used)
    if (length(unset) > 0) {
        stop(unset_region_text(unset, setdiff(used, unset)), call. = FALSE)
    }
    whole_regions(template.df)
}

# what to do about the directions without a region; `set` has one
unset_region_text <- function(unset, set = character(0)) {
    words <- paste(direction_words[unset], collapse = " and ")
    flags <- paste0("expressed.", unset, " = FALSE", collapse = ", ")
    other <- if (length(set) == 1) {
        paste0("\n  Only the ", direction_words[[set]], " primers: ",
            "mode.directionality = \"", set, "\"")
    }
    paste0("No binding region is set for ", words, " primers. Where they may ",
        "bind follows from what you want to express:\n",
        "  The whole template is expressed (primers start at its first and ",
        "end at its last base):\n",
        "    templates <- assign_binding_regions(templates)\n",
        "  A window that is not expressed, such as a leader that the vector ",
        "replaces, here 40 bases:\n",
        "    templates <- assign_binding_regions(templates, ",
        "regions = c(1, 40), ", flags, ")", other,
        "\nSee vignette(\"binding_regions\", package = \"openPrimeR\").")
}
