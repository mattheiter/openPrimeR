# Binding regions from a table (ticket E9-27). One table says where the primers
# may bind in the templates that are not expressed throughout: one row for each
# template and direction with the first and last position of the region. The
# table is the one input of such regions; regions_from_annotation makes it from
# a GFF3 or BED file, locate_anchor makes one from a motif or a primer, and a
# data frame of the user's own annotation already is one.

region_columns <- c("template", "direction", "start", "end")

# the ID of a template without the '>' of its FASTA header, which read_templates
# keeps; a table may name the template with or without it
template_key <- function(id) {
    sub("^>", "", as.character(id))
}

#' Binding Regions from an Annotation File
#'
#' Reads the regions where primers may bind from a GFF3 or BED file, as the
#' table that \code{\link{assign_binding_regions}} takes as \code{regions}. Look
#' at the table and edit it before you use it.
#'
#' The positions count from the first base of the template as it is given
#' (gaps of an alignment count). GFF3 is read with the sequence ID as the
#' template, the feature type, and the attributes \code{Direction}
#' (\code{fw} or \code{rev}; \code{fw} if missing) and \code{Expressed}
#' (\code{true} or \code{false}). BED is read with the name of the sequence as
#' the template and positions counted from 0, as BED does; \code{direction}
#' tells the direction, since the file cannot.
#'
#' @param file A GFF3 (\code{.gff3}, \code{.gff}) or BED (\code{.bed}) file.
#' @param feature The feature type to take from a GFF3 file, such as
#' \code{"signal_peptide"} or \code{"CDS"}; \code{NULL} takes all features.
#' @param direction The direction of the regions that do not name one:
#' \code{"fw"} or \code{"rev"}.
#' @param id The GFF3 attribute that holds the ID of the template, instead of
#' the sequence ID (for example \code{"Parent"} or \code{"gene"}).
#' @return A data frame with the columns \code{template}, \code{direction},
#' \code{start}, \code{end}, and \code{expressed} where the file says it.
#' @export
#' @examples
#' file <- system.file("extdata", "showcase",
#'     "Homo_sapiens_TRBV_regions.gff3", package = "openPrimeR")
#' regions <- regions_from_annotation(file, "signal_peptide")
#' head(regions)
regions_from_annotation <- function(file, feature = NULL,
    direction = c("fw", "rev"), id = NULL) {
    direction <- match.arg(direction)
    if (length(file) != 1 || !file.exists(file)) {
        stop("The annotation file '", paste(file, collapse = ", "),
            "' does not exist.", call. = FALSE)
    }
    kind <- tolower(tools::file_ext(sub("\\.gz$", "", file)))
    table <- switch(kind,
        gff3 = , gff = read_gff3_regions(file, feature, direction, id),
        bed = read_bed_regions(file, direction),
        stop("The type of '", basename(file), "' is not supported: use a ",
            "GFF3 (.gff3, .gff) or BED (.bed) file.", call. = FALSE))
    if (nrow(table) == 0) {
        for_feature <- ""
        if (!is.null(feature)) {
            for_feature <- sprintf(" for the feature '%s'", feature)
        }
        stop("No region found in '", basename(file), "'", for_feature, ".",
            call. = FALSE)
    }
    rownames(table) <- NULL
    table
}

read_table_lines <- function(file, columns) {
    lines <- readLines(file, warn = FALSE)
    skipped <- !nzchar(trimws(lines)) | grepl("^(#|track|browser)", lines)
    lines <- lines[!skipped]
    fields <- strsplit(lines, "\t", fixed = TRUE)
    short <- lengths(fields) < columns
    if (any(short)) {
        stop("Line ", which(short)[1], " of '", basename(file), "' has fewer ",
            "than ", columns, " tab-separated columns.", call. = FALSE)
    }
    fields
}

# the value of a key in the attribute column of a GFF3 line (NA if missing)
gff3_attribute <- function(attributes, key) {
    pattern <- paste0("(^|;)", key, "=([^;]*)")
    found <- regmatches(attributes, regexec(pattern, attributes))
    value <- function(x) {
        if (length(x) == 3) utils::URLdecode(x[3]) else NA_character_
    }
    vapply(found, value, character(1))
}

read_gff3_regions <- function(file, feature, direction, id) {
    fields <- read_table_lines(file, 9L)
    get <- function(i) vapply(fields, function(x) x[i], character(1))
    type <- get(3)
    keep <- if (is.null(feature)) rep(TRUE, length(type)) else type %in% feature
    attributes <- get(9)[keep]
    template <- get(1)[keep]
    if (!is.null(id)) {
        template <- gff3_attribute(attributes, id)
        if (anyNA(template)) {
            stop("Some features have no attribute '", id, "'.", call. = FALSE)
        }
    }
    start <- suppressWarnings(as.integer(get(4)[keep]))
    end <- suppressWarnings(as.integer(get(5)[keep]))
    if (anyNA(start) || anyNA(end)) {
        stop("The start and end of a GFF3 feature must be whole numbers.",
            call. = FALSE)
    }
    named <- tolower(gff3_attribute(attributes, "Direction"))
    if (!all(named %in% c("fw", "rev", NA))) {
        stop("The attribute 'Direction' must be fw or rev.", call. = FALSE)
    }
    named[is.na(named)] <- direction
    table <- data.frame(template = template, direction = named, start = start,
        end = end, stringsAsFactors = FALSE)
    flag <- tolower(gff3_attribute(attributes, "Expressed"))
    if (!all(is.na(flag))) {
        table$expressed <- ifelse(is.na(flag), NA, flag %in% c("true", "yes"))
    }
    table
}

read_bed_regions <- function(file, direction) {
    fields <- read_table_lines(file, 3L)
    get <- function(i) vapply(fields, function(x) x[i], character(1))
    start <- suppressWarnings(as.integer(get(2)))
    end <- suppressWarnings(as.integer(get(3)))
    if (anyNA(start) || anyNA(end)) {
        stop("The start and end of a BED line must be whole numbers.",
            call. = FALSE)
    }
    # BED counts from 0 and the end is not part of the region
    data.frame(template = get(1), direction = direction, start = start + 1L,
        end = end, stringsAsFactors = FALSE)
}

# stops with what is wrong with a table of regions, naming the templates
check_region_table <- function(regions, template.df) {
    if (!is.data.frame(regions) || !all(region_columns %in% names(regions))) {
        stop("'regions' must be a data frame with the columns ",
            paste(region_columns, collapse = ", "), ".", call. = FALSE)
    }
    if (nrow(regions) == 0) {
        stop("'regions' has no rows.", call. = FALSE)
    }
    template <- template_key(regions$template)
    if (!all(regions$direction %in% c("fw", "rev"))) {
        stop("The column 'direction' of 'regions' must be fw or rev.",
            call. = FALSE)
    }
    names_of <- function(bad) {
        paste(utils::head(unique(template[bad]), 5), collapse = ", ")
    }
    unknown <- !template %in% template_key(template.df$ID)
    if (any(unknown)) {
        stop(sum(unknown), " regions name templates that are not in the ",
            "template data frame, for example ", names_of(unknown), ".",
            call. = FALSE)
    }
    numbers <- is.numeric(regions$start) && is.numeric(regions$end) &&
        !anyNA(regions$start) && !anyNA(regions$end)
    if (!numbers) {
        stop("'start' and 'end' of 'regions' must be numbers.", call. = FALSE)
    }
    twice <- duplicated(paste(template, regions$direction))
    if (any(twice)) {
        stop("Templates with more than one region in a direction: ",
            names_of(twice), ".", call. = FALSE)
    }
    backwards <- regions$start > regions$end | regions$start < 1
    if (any(backwards)) {
        stop("Regions that start before 1 or end before they start: ",
            names_of(backwards), ".", call. = FALSE)
    }
    size <- nchar(template.df$InputSequence)[
        match(template, template_key(template.df$ID))]
    outside <- regions$end > size
    if (any(outside)) {
        stop("Regions that end after the end of the template: ",
            names_of(outside), ".", call. = FALSE)
    }
    invisible(regions)
}

# what assign_binding_regions says after it took a table
describe_regions <- function(template.df, regions) {
    for (direction in c("fw", "rev")) {
        rows <- regions$direction == direction
        if (!any(rows)) {
            next
        }
        width <- regions$end[rows] - regions$start[rows] + 1
        flag <- if ("expressed" %in% names(regions)) {
            regions$expressed[rows]
        } else {
            rep(NA, sum(rows))
        }
        kind <- if (all(flag %in% FALSE)) {
            "not expressed"
        } else if (all(flag %in% TRUE)) {
            "expressed"
        } else {
            "expressed as declared"
        }
        message(direction, ": ", sum(rows), " of ", nrow(template.df),
            " templates got a region (", kind, ", ", min(width), " to ",
            max(width), " bp).")
    }
    missing <- setdiff(template_key(template.df$ID),
        template_key(regions$template))
    if (length(missing) > 0) {
        message("Templates without any region: ", length(missing), ", for ",
            "example ", paste(utils::head(missing, 3), collapse = ", "), ".")
    }
}

# The table of one interval for all templates: regions = c(start, end) or
# list(fw = c(start, end), rev = c(start, end)). A forward interval counts from
# the first base of a template, a reverse interval from the last one (as in
# version 1: c(1, 30) is the last 30 bases), and is cut at the template.
regions_from_interval <- function(template.df, regions) {
    if (is.numeric(regions)) {
        regions <- list(fw = regions, rev = regions)
    }
    named <- is.list(regions) && !is.null(names(regions)) &&
        all(names(regions) %in% c("fw", "rev"))
    numbers <- named && all(vapply(regions, is.numeric, logical(1)))
    if (!numbers || any(lengths(regions) != 2L)) {
        stop("'regions' must be a table, one interval c(start, end) for all ",
            "templates, or a list of such intervals named fw and rev.",
            call. = FALSE)
    }
    size <- nchar(template.df$InputSequence)
    rows <- lapply(names(regions), function(direction) {
        interval <- regions[[direction]]
        if (anyNA(interval) || interval[1] < 1 || interval[1] > interval[2]) {
            stop("An interval needs 1 <= start <= end.", call. = FALSE)
        }
        if (direction == "fw") {
            start <- rep(interval[1], length(size))
            end <- pmin(interval[2], size)
        } else {
            start <- pmax(1, size - interval[2] + 1)
            end <- size - interval[1] + 1
        }
        data.frame(template = template.df$ID, direction = direction,
            start = start, end = end, stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
}

# the part of assign_binding_regions that takes a table of regions
assign_regions_table <- function(template.df, regions, gap.char, expressed.fw,
    expressed.rev, reading.frame, coding.start, coding.end) {
    if (!is(template.df, "Templates")) {
        stop("Please supply a valid template data frame.")
    }
    if (!is.data.frame(regions)) {
        regions <- regions_from_interval(template.df, regions)
    }
    check_region_table(regions, template.df)
    part <- function(direction) {
        rows <- regions[regions$direction == direction, , drop = FALSE]
        if (nrow(rows) == 0) {
            return(NULL)
        }
        row <- match(template_key(rows$template), template_key(template.df$ID))
        data.frame(template = template.df$ID[row], start = rows$start,
            end = rows$end, stringsAsFactors = FALSE)
    }
    declared <- function(direction, given) {
        if (!is.null(given) || !"expressed" %in% names(regions)) {
            return(given)
        }
        rows <- regions[regions$direction == direction, , drop = FALSE]
        row <- match(template_key(template.df$ID), template_key(rows$template))
        flag <- rows$expressed[row]
        if (all(is.na(flag))) NULL else !flag %in% FALSE
    }
    result <- assign_binding_regions.data.frame(template.df, part("fw"),
        part("rev"), gap.char = gap.char,
        expressed.fw = declared("fw", expressed.fw),
        expressed.rev = declared("rev", expressed.rev),
        reading.frame = reading.frame, coding.start = coding.start,
        coding.end = coding.end)
    describe_regions(template.df, regions)
    result
}
