# Binding regions defined by an anchor, and their validation (ticket E5-07).

#' Locate an Anchor in the Templates
#'
#' Finds a motif, or the site of an existing primer, in every template, for
#' defining binding regions relative to it (see
#' \code{\link{assign_binding_regions}}). All sites with up to
#' \code{mismatches} mismatches on the strand of the \code{direction} are
#' considered, in the whole template.
#'
#' @param template.df A \code{Templates} object.
#' @param sequence The motif or the primer, 5' to 3'. IUPAC codes are allowed.
#' @param direction \code{fw} if the sequence is a forward primer or a motif of
#' the forward strand, \code{rev} if it is a reverse primer or the reverse
#' complement of a motif of the forward strand.
#' @param mismatches The number of mismatches up to which a site counts.
#' @param flank Two numbers, the bases to add before the start and after the
#' end of the site on the forward strand, to make the region.
#'
#' @return A data frame with a row for each template: \code{template} (ID),
#' \code{start} and \code{end} of the region on the forward strand (positions of
#' the ungapped sequence, \code{NA} if there is no site), \code{site_start},
#' \code{site_end}, \code{mismatches}, \code{sites} (the number of sites with
#' the fewest mismatches) and \code{status}: \code{found}, \code{missing} or
#' \code{ambiguous}, where there is more than one best site. The first best
#' site is used. Pass the result to \code{assign_binding_regions} as
#' \code{fw} or \code{rev}.
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' sites <- locate_anchor(template.df, "CAGGTGCAGCTGGTGGAGTC", "fw",
#'     mismatches = 3, flank = c(0, 10))
#' table(sites$status)
locate_anchor <- function(template.df, sequence, direction = c("fw", "rev"),
    mismatches = 0, flank = c(0, 0)) {
    direction <- match.arg(direction)
    if (!is(template.df, "Templates")) {
        stop("Please supply a valid template data frame.")
    }
    if (length(sequence) != 1 || is.na(sequence) || sequence == "") {
        stop("Please supply one sequence.")
    }
    if (length(flank) != 2 || any(flank < 0)) {
        stop("'flank' needs two non-negative numbers.")
    }
    n <- nrow(template.df)
    width <- nchar(as.character(template.df$Sequence))
    whole <- as.data.frame(template.df)
    whole$Allowed_Start_fw <- 1L
    whole$Allowed_End_fw <- width
    whole$Allowed_Start_rev <- 1L
    whole$Allowed_End_rev <- width
    primer <- data.frame(ID = "anchor", Forward = "", Reverse = "",
        stringsAsFactors = FALSE)
    primer[[if (direction == "fw") "Forward" else "Reverse"]] <- sequence
    found <- core_off_targets(primer, whole, as.integer(mismatches), "any",
        max.free.energy = NA_real_, stretch.3prime = 0, max.sites = 5e6)
    sites <- found$sites
    # a forward sequence equals the forward strand, a reverse one its complement
    strand <- if (direction == "fw") "+" else "-"
    sites <- sites[sites$direction == direction & sites$strand == strand, ,
        drop = FALSE]
    best <- tapply(sites$mismatches, sites$template, min)
    result <- data.frame(template = template.df$ID, start = NA_integer_,
        end = NA_integer_, site_start = NA_integer_, site_end = NA_integer_,
        mismatches = NA_integer_, sites = 0L, status = "missing",
        stringsAsFactors = FALSE)
    if (nrow(sites) > 0) {
        sites <- sites[sites$mismatches == best[as.character(sites$template)], ,
            drop = FALSE]
        sites <- sites[order(sites$template, sites$start), , drop = FALSE]
        count <- tabulate(sites$template, n)
        first <- sites[!duplicated(sites$template), , drop = FALSE]
        row <- first$template
        result$site_start[row] <- first$start
        result$site_end[row] <- first$end
        result$mismatches[row] <- first$mismatches
        result$sites <- count
        result$start[row] <- pmax(1L, as.integer(first$start - flank[1]))
        result$end[row] <- pmin(width[row], as.integer(first$end + flank[2]))
        result$status[row] <- ifelse(count[row] > 1, "ambiguous", "found")
    }
    result
}

#' Alignment Columns of a Reference Interval
#'
#' Translates an interval of one reference template, counted in its ungapped
#' sequence, to the columns of the alignment, for use as a forward binding
#' region in \code{\link{assign_binding_regions}}: the numeric intervals given
#' there count positions of the (gapped) input sequences.
#'
#' @param template.df A \code{Templates} object of aligned sequences.
#' @param reference The ID of the reference template.
#' @param interval Start and end in the ungapped sequence of the reference.
#' @param gap.char The gap character.
#'
#' @return The first and last alignment column of the interval.
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' reference_columns(template.df, template.df$ID[1], c(10, 40))
reference_columns <- function(template.df, reference, interval,
    gap.char = "-") {
    if (!is(template.df, "Templates")) {
        stop("Please supply a valid template data frame.")
    }
    row <- match(reference, template.df$ID)
    if (is.na(row)) {
        stop("The reference '", reference, "' is not a template.")
    }
    aligned <- strsplit(as.character(template.df$InputSequence[row]), "")[[1]]
    residue <- cumsum(aligned != gap.char)
    outside <- interval[1] < 1 || interval[2] > max(residue)
    if (length(interval) != 2 || interval[1] > interval[2] || outside) {
        stop("The interval has to lie within the reference, which has ",
            max(residue), " bases.")
    }
    columns <- c(which(residue >= interval[1] & aligned != gap.char)[1],
        which(residue >= interval[2] & aligned != gap.char)[1])
    columns
}

#' Assignment of Binding Regions from Located Anchors
#'
#' @param template.df Template data frame.
#' @param fw,rev Data frames of \code{\link{locate_anchor}}, or \code{NULL}.
#' @param optimize.region Not supported: must be \code{FALSE}.
#' @param primer.length Not used.
#' @param gap.char The gap character for aligned sequences.
#' @inheritParams set_coding_columns
#' @param regions Not used by this method, see
#' \code{\link{assign_binding_regions}}.
#' @return The template data frame with assigned binding regions. A template
#' without a site has no region in that direction.
#' @export
#' @keywords internal
assign_binding_regions.data.frame <- function(template.df, fw, rev,
    optimize.region = FALSE, primer.length = 20, gap.char = "-",
    expressed.fw = NULL, expressed.rev = NULL, reading.frame = NULL,
    coding.start = NULL, coding.end = NULL, regions = NULL) {
    template.df$Sequence <- ungap_sequence(template.df$InputSequence, gap.char)
    regions <- function(located, direction) {
        if (is.null(located)) {
            return(NULL)
        }
        row <- match(template.df$ID, located$template)
        if (anyNA(row) || !all(c("start", "end") %in% names(located))) {
            stop("The anchors do not match the templates: locate them with ",
                "'locate_anchor' on this template data frame.")
        }
        retrieve_leader_region(template.df, direction, located$start[row],
            located$end[row], gap.char, TRUE)
    }
    fw.region <- regions(if (missing(fw)) NULL else fw, "fw")
    rev.region <- regions(if (missing(rev)) NULL else rev, "rev")
    parts <- Filter(Negate(is.null), list(fw.region, rev.region))
    leaders <- do.call(cbind, parts)
    leaders$TemplateIdentifier <- template.df$Identifier
    template.df <- add_uniform_leaders_to_seqs(template.df, leaders)
    set_coding_columns(template.df, expressed.fw, expressed.rev,
        reading.frame, coding.start, coding.end)
}

#' Validate Binding Regions
#'
#' Shows the binding region of every template and flags the ones that are
#' missing, shorter than wanted, or lie far from the others.
#'
#' @param template.df A \code{Templates} object with binding regions.
#' @param direction \code{fw} or \code{rev}.
#' @param min.length The shortest wanted region, by default none.
#' @param outliers The number of median absolute deviations from the median
#' position (from the 5' end of the template for forward regions, from the 3'
#' end for reverse ones) beyond which a region is an outlier.
#'
#' @return A data frame with a row per template: \code{template}, \code{start},
#' \code{end}, \code{length}, \code{region} (the sequence), and \code{status},
#' \code{ok}, \code{missing}, \code{too short} or \code{outlying}. A warning
#' counts the templates that are not \code{ok}.
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' checked <- validate_binding_regions(template.df, "fw", min.length = 20)
#' table(checked$status)
validate_binding_regions <- function(template.df, direction = c("fw", "rev"),
    min.length = NULL, outliers = 5) {
    direction <- match.arg(direction)
    if (!is(template.df, "Templates")) {
        stop("Please supply a valid template data frame.")
    }
    start <- as.numeric(template.df[[paste0("Allowed_Start_", direction)]])
    end <- as.numeric(template.df[[paste0("Allowed_End_", direction)]])
    width <- nchar(as.character(template.df$Sequence))
    length.of <- end - start + 1
    status <- rep.int("ok", length(start))
    missing <- is.na(start) | is.na(end) | length.of < 1
    from.end <- if (direction == "fw") start else width - end
    center <- 0
    spread <- 1
    if (!all(missing)) {
        center <- stats::median(from.end[!missing])
        spread <- max(stats::mad(from.end[!missing]), 1)
    }
    outlying <- !missing & abs(from.end - center) > outliers * spread
    short <- !missing & !is.null(min.length) & length.of < min.length
    status[outlying] <- "outlying"
    status[short] <- "too short"
    status[missing] <- "missing"
    region <- as.character(template.df[[paste0("Allowed_", direction)]])
    result <- data.frame(template = template.df$ID, start = start, end = end,
        length = ifelse(missing, NA, length.of), region = region,
        status = status, stringsAsFactors = FALSE)
    kinds <- c("missing", "too short", "outlying")
    bad <- table(factor(status[status != "ok"], levels = kinds))
    if (any(bad > 0)) {
        warning("Binding regions (", direction, "): ", bad[["missing"]],
            " missing, ", bad[["too short"]], " too short, ",
            bad[["outlying"]], " outlying of ", length(status), " templates.",
            call. = FALSE)
    }
    have <- paste0(sum(!missing), " of ", length(status),
        " templates have a region")
    if (!all(missing)) {
        have <- paste0(have, ", ", range_text(length.of[!missing]), " nt")
    }
    summary <- c(have, paste0("Status: ", count_text(status)))
    result_table(result, paste0("Binding region validation (", direction, ")"),
        summary)
}
