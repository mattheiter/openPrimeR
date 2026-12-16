# Coverage of the templates and the binding regions of the templates (split from templates.R, E9-34).

#' @rdname TemplatesFunctions
#' @name TemplatesFunctions
#' @aliases update_template_cvg
#' @return \code{update_template_cvg} returns an object of class
#' \code{Templates} with updated coverage columns.
#' @export
#' @examples
#'
#' # Annotate the coverage of the templates
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- check_constraints(primer.df, template.df, settings)
#' template.df <- update_template_cvg(template.df, primer.df)
update_template_cvg <- function(template.df, primer.df,
                                mode.directionality = NULL) {
    if (length(template.df) == 0 || length(primer.df) == 0) {
        # nothing to update ...
        return(NULL)
    }
    if (!is(primer.df, "Primers")) {
        stop("Please supply a valid primer data frame.")
    }
    if (!is(template.df, "Templates")) {
        stop("Please provide a valid template data frame.")
    }
    primer.df <- without_partners(primer.df)
    # check whether primers and templates correspond to one another
    if (!check_correspondence(primer.df, template.df)) {
        msg <- paste(
            "Could not match all coverage events to the input template data frame.",
            "Please check whether the primers and templates correspond."
        )
        stop(msg)
    }
    if (is.null(mode.directionality)) {
        mode.directionality <- get_analysis_mode(primer.df)
    } else {
        mode.directionality <- match.arg(mode.directionality, c("fw", "rev", "both"))
    }
    cvg.matrix <- get_coverage_matrix(primer.df, template.df) # template x primers: 1/0
    if (length(cvg.matrix) != 0) {
        # require any primer to cover a template
        # for direction "both": covered seqs are fw AND rev primers
        idx <- lapply(seq_len(nrow(cvg.matrix)), function(x) {
            which(cvg.matrix[x, ] != 0)
        }) # idx of covering primers per template
    } else {
        idx <- NULL
    }
    # add columns:
    cols <- c("Covered_By_Primers")
    extra.cols <- c(paste(cols, "_fw", sep = ""), paste(cols, "_rev", sep = ""))
    all.cols <- c(cols, extra.cols)
    for (i in seq_along(all.cols)) {
        template.df[, all.cols[i]] <- rep("", nrow(template.df))
    }
    cols <- c("primer_coverage")
    extra.cols <- c(paste(cols, "_fw", sep = ""), paste(cols, "_rev", sep = ""))
    all.cols <- c(cols, extra.cols)
    for (i in seq_along(all.cols)) {
        template.df[, all.cols[i]] <- rep(0, nrow(template.df))
    }
    if (length(idx) != 0) {
        fw.primer.idx <- which(primer.df$Forward != "")
        rev.primer.idx <- which(primer.df$Reverse != "")
        if (mode.directionality == "both") { # require fw & rev binding events
            # coverage by both a foward and a reverse primer?
            both.idx <- sapply(idx, function(x) any(x %in% fw.primer.idx) & any(x %in% rev.primer.idx))
            primer.IDs <- lapply(seq_along(idx), function(x) if (both.idx[x]) primer.df$Identifier[idx[[x]]] else numeric(0))
        } else {
            primer.IDs <- lapply(idx, function(x) primer.df$Identifier[x])
        }
        template.df$Covered_By_Primers <- vapply(primer.IDs, function(x) paste(x, collapse = ","), character(1))
        # n.b.: for primers with two directions, template cvg is total nbr of fw/rev primers!
        template.df$primer_coverage <- vapply(primer.IDs, length, integer(1))
        # individual direction coverage:
        new.entries <- data.frame(
            Covered_By_Primers_fw = "",
            primer_coverage_fw = 0,
            Covered_By_Primers_rev = "",
            primer_coverage_rev = 0, stringsAsFactors = FALSE
        )
        col.idx <- which(!colnames(new.entries) %in% colnames(template.df))
        if (length(col.idx) != 0) {
            # add missing fields
            template.df <- cbind(template.df, new.entries[, col.idx])
        }
        if (mode.directionality == "fw" || mode.directionality == "both") {
            idx.fw <- lapply(idx, function(x) intersect(x, fw.primer.idx))
            primer.IDs.fw <- lapply(idx.fw, function(x) primer.df$Identifier[x])
            template.df$Covered_By_Primers_fw <- vapply(primer.IDs.fw, function(x) {
                paste(x,
                    collapse = ","
                )
            }, character(1))
            template.df$primer_coverage_fw <- vapply(primer.IDs.fw, length, integer(1))
        }
        if (mode.directionality == "rev" || mode.directionality == "both") {
            idx.rev <- lapply(idx, function(x) intersect(x, rev.primer.idx))
            primer.IDs.rev <- lapply(idx.rev, function(x) primer.df$Identifier[x])
            template.df$Covered_By_Primers_rev <- vapply(primer.IDs.rev, function(x) {
                paste(x,
                    collapse = ","
                )
            }, character(1))
            template.df$primer_coverage_rev <- vapply(primer.IDs.rev, length, integer(1))
        }
    }
    return(template.df)
}

#' @rdname TemplatesFunctions
#' @name TemplatesFunctions
#' @aliases adjust_binding_regions
#' @details
#' When modifying binding regions with \code{adjust_binding_regions}, new
#' binding intervals can be specified via \code{fw} and \code{rev}
#' for forward and reverse primers, respectively. The new regions should
#' be provided relative to the existing definition of binding regions
#' in \code{template.df}.
#' For specifying the new binding regions, position \code{0} refers to
#' the first position after the end of the existing
#' binding region. Hence, negative positions relate to regions within the
#' existing binding region, while non-negative values relate to positions
#' outside the defined binding region.
#'
#' @return \code{adjust_binding_regions} returns a \code{Templates} object with
#' updated binding regions.
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' # Extend the binding region by one position
#' relative.interval <- c(-max(template.df$Allowed_End_fw), 0)
#' template.df.adj <- adjust_binding_regions(template.df, relative.interval)
#' # compare old and new annotations:
#' head(cbind(template.df$Allowed_Start_fw, template.df$Allowed_End_fw))
#' head(cbind(template.df.adj$Allowed_Start_fw, template.df.adj$Allowed_End_fw))
adjust_binding_regions <- function(template.df, region.fw, region.rev) {
    if (!is(template.df, "Templates")) {
        stop("'template.df' should be a 'Templates' object.")
    }
    if (missing(region.fw)) {
        region.fw <- NULL
    }
    if (missing(region.rev)) {
        region.rev <- NULL
    }
    given <- c(fw = length(region.fw) != 0, rev = length(region.rev) != 0)
    unset <- unset_directions(template.df, names(given)[given])
    if (length(unset) != 0) {
        stop("There is no ", paste(direction_words[unset], collapse = " or "),
            " binding region to adjust. Set it with assign_binding_regions().",
            call. = FALSE)
    }
    if (length(region.fw) != 0) {
        if (length(region.fw) != 2) {
            stop("'region.fw' wasn't an interval.")
        }
        min <- region.fw[1]
        max <- region.fw[2]
        template.df <- update.individual.binding.region(min, max, template.df, "fw")
    }
    if (length(region.rev) != 0) {
        if (length(region.rev) != 2) {
            stop("'region.rev' wasn't an interval.")
        }
        min <- region.rev[1]
        max <- region.rev[2]
        template.df <- update.individual.binding.region(min, max, template.df, "rev")
    }
    return(template.df)
}
#' Adjustment of Existing Binding Regions for one Direction.
#'
#' Adjusts the existing annotation of binding regions by specifying
#' an interval relative to the existing binding region.
#'
#' Position \code{0} indicates the first position after the existing
#' binding region. Hence, negative positions adjust the binding region towards
#' the existing binding regions and non-negative positionis extend
#' the existing binding region definition aways from the existing target region.
#'
#' @param min Position where binding should start.
#' @param max End position of binding.
#' @param template.df Template data frame.
#' @param mode.directionality Directionality of primers.
#' @return Template data frame with updated binding regions.
#' @keywords internal
update.individual.binding.region <- function(min, max, template.df, mode.directionality) {
    # min/max: new setting for binding position relative to target region
    allowed.start.initial <- paste("Allowed_Start_", mode.directionality, "_initial",
        sep = ""
    )
    allowed.start <- paste("Allowed_Start_", mode.directionality, sep = "")
    allowed.end.initial <- paste("Allowed_End_", mode.directionality, "_initial",
        sep = ""
    )
    allowed.end <- paste("Allowed_End_", mode.directionality, sep = "")
    allowed.region <- paste("Allowed_", mode.directionality, sep = "")
    if (mode.directionality == "fw") {
        target.pos <- template.df[, allowed.end.initial] + 1 # absolute target position
    } else {
        target.pos <- template.df[, allowed.start.initial] - 1
    }
    if (length(min) != 0 && length(max) != 0) {
        # start
        if (mode.directionality == "fw") {
            new.start <- sapply(target.pos + min, function(x) max(x, 1))
            sel <- new.start >= nchar(template.df$Sequence)
            new.start[sel] <- nchar(template.df$Sequence)[sel]
            template.df[, allowed.start] <- new.start
        } else {
            new.end <- sapply(seq_len(nrow(template.df)), function(x) {
                min(target.pos[x] -
                    min, nchar(template.df$Sequence[x]))
            })
            new.end[new.end <= 0] <- 1
            template.df[, allowed.end] <- new.end
        }
        # end
        if (mode.directionality == "fw") {
            new.end <- sapply(seq_len(nrow(template.df)), function(x) {
                min(target.pos[x] +
                    max, nchar(template.df$Sequence[x]))
            })
            new.end[new.end <= 0] <- 1
            template.df[, allowed.end] <- new.end
        } else {
            new.start <- sapply(target.pos - max, function(x) max(x, 1))
            template.df[, allowed.start] <- new.start
        }
        # update allowed region
        template.df[, allowed.region] <- substring(template.df$Sequence, template.df[
            ,
            allowed.start
        ], template.df[, allowed.end])
    }
    return(template.df)
}
#' Assign Binding Regions to Templates
#'
#' Sets where the primers may bind in the templates: the whole template, one
#' interval for all templates, or a table with a region for each template and
#' direction. Where primers may bind follows from what you want to express, so
#' openPrimeR does not choose a region for you.
#'
#' @param template.df An object of class \code{Templates}.
#' @param fw Binding regions for forward primers. Either a numeric interval
#' indicating a uniform
#' binding range relative to the template 5' end or a path to a FASTA file
#' providing
#' binding sequences for every template. If \code{fw} is missing, only
#' \code{rev} is considered.
#' @param rev Binding regions for reverse primers. Either a numeric interval
#' indicating a uniform
#' binding range relative to the template 3' end or the path to a FASTA file
#' providing
#' binding sequences for every template. If \code{rev} is missing,
#' only \code{fw} is considered.
#' @param optimize.region Not supported: binding regions are not adjusted to
#' secondary structures of the templates, and \code{TRUE} is an error.
#' @param primer.length Not used.
#' @param gap.char The character in the input file representing gaps.
#' @rdname assign_binding_regions
#' @name assign_binding_regions
#' @aliases assign_binding_regions
#' @details
#' Binding regions are defined using \code{assign_binding_regions}, where
#' the arguments \code{fw} and \code{rev} provide data describing
#' the binding regions of the forward and reverse primers, respectively.
#' To specify binding regions for each template
#' individually, \code{fw} and \code{rev} should provide the paths to FASTA files. The headers of these
#' FASTA file should match the headers of the loaded \code{template.df}
#' and the sequences in the files specified by \code{fw} and \code{rev} should indicate
#' the target binding regions.
#'
#' To specify uniform binding regions,
#' \code{fw} and \code{rev} should be numeric intervals indicating the allowed
#' binding range for primers in the templates. Setting the forward interval
#' to (1,30) indicates that the first 30 bases should be used for forward primers
#' and specifying the reverse interval to (1,30) indicates that the last
#' 30 bases should be used for reverse primer binding.
#'
#' Binding regions can also be defined relative to an anchor found in every
#' template: \code{fw} or \code{rev} may be the result of
#' \code{\link{locate_anchor}} for a motif or an existing primer, with the
#' flanks that make the region. Intervals of a reference template are translated
#' to alignment columns with \code{\link{reference_columns}}, and
#' \code{\link{validate_binding_regions}} reports missing, short and outlying
#' regions.
#'
#' \strong{Two kinds of binding regions.} A region that is expressed has no
#' range of its own: the forward primer starts at the first base to express and
#' the reverse primer ends at the last base to express (the end of the template,
#' or \code{coding.end}), only the length of the primer varies (within the primer length limits of the settings).
#' \code{assign_binding_regions(template.df)}, without any other argument,
#' anchors both directions, and so does \code{expressed.fw = TRUE} or
#' \code{expressed.rev = TRUE} without regions; \code{coding.start} and
#' \code{coding.end} move the anchors of the forward and the reverse primers
#' (give them with \code{expressed.fw = TRUE} or \code{expressed.rev = TRUE};
#' without it, they only say where the codons begin and end in the regions
#' that are set). A mismatch of such a primer must not change an
#' amino acid. A region that is not expressed (a leader that the vector
#' replaces, a UTR) is a window that you give with \code{fw} and \code{rev}:
#' primers may lie anywhere in it and any mismatch up to the limit counts. Declare
#' it with \code{expressed.fw = FALSE} or \code{expressed.rev = FALSE}. Sites
#' that start one base later than the anchor do not count in an anchored
#' region, because they lose a base of what is to be expressed.
#'
#' The binding regions are no longer optimized for secondary structures of the
#' templates: \code{optimize.region = TRUE} is an error.
#'
#' Where a binding region is expressed, which is assumed unless
#' \code{expressed.fw} or \code{expressed.rev} say otherwise, a binding event
#' with mismatches counts only if the primer changes no amino acid of the
#' product. The codons are those from \code{coding.start} on, in which case
#' mismatches before it are allowed, else those of \code{reading.frame} (the
#' whole template is then taken to be coding), else those of the only frame in
#' which the template has no stop codon. Without any of these, events with
#' mismatches do not count on the template, and the coverage evaluation lists
#' such templates. Positions refer to the ungapped \code{Sequence}. The four
#' arguments take one value for all templates or one per template, are stored in
#' the columns \code{Expressed_fw}, \code{Expressed_rev}, \code{Reading_Frame}
#' and \code{Coding_Start}, and can be set without assigning regions.
#'
#' @param expressed.fw,expressed.rev Whether the forward or reverse binding
#' region is expressed.
#' @param reading.frame The number of bases before the first complete codon
#' (0, 1 or 2).
#' @param coding.start The position at which the coding sequence starts.
#' @param regions A table of binding regions that are windows, with one row
#' for each template and direction and the columns \code{template} (the ID),
#' \code{direction} (\code{fw} or \code{rev}), \code{start} and \code{end}
#' (positions in the template as given, counted from its first base for both
#' directions), and optionally \code{expressed}. Make it with
#' \code{\link{regions_from_annotation}}, or use your own data frame. One
#' interval \code{c(start, end)}, or a list of intervals named \code{fw} and
#' \code{rev}, applies to all templates: a forward interval counts from the
#' first base, a reverse interval from the last base (\code{c(1, 30)} is the
#' last 30 bases), and is cut at the end of short templates. \code{fw} and
#' \code{rev} as intervals or region files are deprecated.
#' @param coding.end The position at which the coding sequence ends, the last
#' base to express: the reverse primer of an anchored region ends there. By
#' default it is the last base of the template; set it where the template
#' continues with a 3' UTR, or to end before the stop codon (a C-terminal tag).
#' @return \code{assign_binding_regions} returns an object of class \code{Templates} with newly assigned binding regions.
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' # Individual binding regions from an annotation file
#' showcase <- function(name) {
#'     system.file("extdata", "showcase", name, package = "openPrimeR")
#' }
#' leaders <- read_templates(showcase("Homo_sapiens_TRBV_templates.fasta"))
#' table <- regions_from_annotation(
#'     showcase("Homo_sapiens_TRBV_regions.gff3"), "signal_peptide"
#' )
#' leaders <- assign_binding_regions(leaders, regions = table)
#' # Assign the first/last 30 bases as forward/reverse binding regions
#' template.df.uniform <- assign_binding_regions(template.df, regions = c(1, 30))
#' # Declare the reverse binding regions as not expressed
#' template.df.utr <- assign_binding_regions(template.df, expressed.rev = FALSE)
#' # Express the whole gene: primers start at the first and end at the last base
#' template.df.gene <- assign_binding_regions(template.df)
assign_binding_regions <- function(template.df, fw = NULL, rev = NULL, optimize.region = FALSE,
                                   primer.length = 20, gap.char = "-",
                                   expressed.fw = NULL, expressed.rev = NULL,
                                   reading.frame = NULL, coding.start = NULL,
                                   coding.end = NULL, regions = NULL) {
    if (!missing(primer.length)) {
        deprecate_v2(
            "The use of 'primer.length'",
            "Binding regions are no longer optimized."
        )
    }
    if (isTRUE(optimize.region)) {
        stop("'optimize.region = TRUE' is no longer supported: binding ",
            "regions are not adjusted to secondary structures of the ",
            "templates. Choose the binding regions with 'regions'.",
            call. = FALSE
        )
    }
    if (!is.null(regions)) {
        if (!is.null(fw) || !is.null(rev)) {
            stop("Give the regions either as 'regions' or as 'fw' and 'rev', ",
                "not both.",
                call. = FALSE
            )
        }
        return(assign_regions_table(
            template.df, regions, gap.char,
            expressed.fw, expressed.rev, reading.frame, coding.start,
            coding.end
        ))
    }
    if (is.numeric(fw) || is.numeric(rev) || is.character(fw) ||
        is.character(rev)) {
        what <- paste(
            "Giving the binding regions as 'fw' and 'rev' (intervals",
            "or region files)"
        )
        instead <- paste(
            "Use 'regions': a table, made with",
            "regions_from_annotation(), or one interval for all templates."
        )
        deprecate_v2(what, instead)
    }
    if (is.data.frame(fw) || is.data.frame(rev)) {
        # regions that were located in the templates
        if (!is(template.df, "Templates")) {
            stop("Please supply a valid template data frame.")
        }
        return(assign_binding_regions.data.frame(template.df, fw, rev,
            gap.char = gap.char, expressed.fw = expressed.fw,
            expressed.rev = expressed.rev, reading.frame = reading.frame,
            coding.start = coding.start, coding.end = coding.end
        ))
    }
    if (is.null(fw) && !is.null(rev)) {
        fw <- eval(parse(text = paste(class(rev), "(0)", sep = "")))
    } else if (is.null(rev) && !is.null(fw)) {
        rev <- eval(parse(text = paste(class(fw), "(0)", sep = "")))
    } else if (is.null(fw) && is.null(rev)) {
        coding <- list(
            expressed.fw, expressed.rev, reading.frame,
            coding.start, coding.end
        )
        if (!is(template.df, "Templates")) {
            stop("Please supply a valid template data frame.")
        }
        if (all(vapply(coding, is.null, logical(1)))) {
            # no region and no declaration: the whole gene is to be expressed
            return(anchor_regions(template.df, c("fw", "rev"), gap.char))
        }
        # a direction is anchored for the templates that it is expressed in
        n <- nrow(template.df)
        wanted <- function(x) {
            if (is.null(x)) rep(FALSE, n) else rep_len(x %in% TRUE, n)
        }
        rows <- list(fw = wanted(expressed.fw), rev = wanted(expressed.rev))
        anchor <- vapply(rows, any, logical(1))
        template.df <- set_coding_columns(
            template.df, expressed.fw,
            expressed.rev, reading.frame, coding.start, coding.end
        )
        if (any(anchor)) {
            before <- template.df
            template.df <- anchor_regions(
                template.df, names(anchor)[anchor],
                gap.char, coding.start, coding.end
            )
            # templates where the direction is not expressed keep their region
            for (direction in names(anchor)[anchor]) {
                keep <- !rows[[direction]]
                columns <- grep(paste0("^Allowed_.*", direction, "|^Anchored_",
                    direction, "$|^Expressed_", direction, "$"),
                    names(template.df), value = TRUE)
                for (column in columns) {
                    old <- if (column %in% names(before)) {
                        before[[column]]
                    } else {
                        rep(FALSE, n)
                    }
                    template.df[[column]][keep] <- old[keep]
                }
            }
        }
        return(template.df)
    }
    if (!is(template.df, "Templates")) {
        stop("Please supply a valid template data frame.")
    }
    UseMethod("assign_binding_regions", fw)
}

# Anchored binding regions (E9-26): an expressed region has no range of its
# own. The forward primer starts at the first base to express (coding.start, by
# default the first base of the template) and the reverse primer ends at the
# last base to express (coding.end, by default the last base of the template). The stored region is the stretch of the template
# that a primer can reach; the sites that start elsewhere are not counted
# (find_binding_events), and candidates start at the anchor
# (enumerate_candidates, initial_candidates).
anchor_regions <- function(
  template.df, directions = c("fw", "rev"),
  gap.char = "-", coding.start = NULL, coding.end = NULL
) {
    span <- 100L
    shortest <- min(nchar(ungap_sequence(template.df$InputSequence, gap.char)))
    span <- min(span, shortest)
    fresh <- assign_binding_regions.numeric(template.df, c(1, span),
        c(1, span),
        gap.char = gap.char
    )
    for (direction in directions) {
        columns <- grep(paste0("^Allowed_.*", direction), names(fresh),
            value = TRUE
        )
        for (column in columns) {
            template.df[[column]] <- fresh[[column]]
        }
        template.df[[paste0("Anchored_", direction)]] <- TRUE
        template.df[[paste0("Expressed_", direction)]] <- TRUE
    }
    if ("fw" %in% directions && !is.null(coding.start)) {
        first <- as.integer(rep_len(coding.start, nrow(template.df)))
        first[is.na(first)] <- 1L
        size <- nchar(template.df$Sequence)
        last <- pmin(size, first + span - 1L)
        template.df$Allowed_Start_fw <- first
        template.df$Allowed_End_fw <- last
        template.df$Allowed_fw <- substr(template.df$Sequence, first, last)
    }
    if ("rev" %in% directions && !is.null(coding.end)) {
        size <- nchar(template.df$Sequence)
        last <- as.integer(rep_len(coding.end, nrow(template.df)))
        last[is.na(last)] <- size[is.na(last)]
        first <- pmax(1L, last - span + 1L)
        template.df$Allowed_Start_rev <- first
        template.df$Allowed_End_rev <- last
        template.df$Allowed_rev <- substr(template.df$Sequence, first, last)
    }
    template.df
}
#' Numeric Assignment of Binding Regions.
#'
#' Numeric S3 generic case for assigning binding regions.
#'
#' @param template.df Template data frame.
#' @param fw Binding region data forward primers.
#' @param rev Binding region data for reverse primers.
#' @param optimize.region Not supported: must be \code{FALSE}.
#' @param primer.length Not used.
#' @inheritParams set_coding_columns
#' @param regions Not used by this method, see
#' \code{\link{assign_binding_regions}}.
#' @return The template data frame with assigned binding regions.
#' @export
#' @keywords internal
assign_binding_regions.numeric <- function(template.df, fw, rev, optimize.region = FALSE,
                                           primer.length = 20, gap.char = "-",
                                           expressed.fw = NULL, expressed.rev = NULL, reading.frame = NULL,
                                           coding.start = NULL, coding.end = NULL, regions = NULL) {
    if (missing(rev)) {
        rev <- NULL
    }
    if (length(fw) > 2 || length(rev) > 2 ||
        length(fw) == 1 || length(rev) == 1) {
        stop("fw or rev were no intervals.")
    }
    template.df$Sequence <- ungap_sequence(template.df$InputSequence, gap.char)
    l.seq <- create_uniform_leaders(fw, rev, template.df, gap.char)
    template.df <- add_uniform_leaders_to_seqs(template.df, l.seq)
    return(set_coding_columns(
        template.df, expressed.fw, expressed.rev,
        reading.frame, coding.start, coding.end
    ))
}
#' Character Assignment of Binding Regions
#'
#' Generic method for assigning the binding region using individual binding regions.
#'
#' @param template.df Template data frame.
#' @param fw FASTA file specifying the forward binding regions.
#' @param rev FASTA file specifying the reverse binding regions.
#' @param optimize.region Not supported: must be \code{FALSE}.
#' @param primer.length Not used.
#' @param gap.char The gap character for aligned sequences.
#' @inheritParams set_coding_columns
#' @param regions Not used by this method, see
#' \code{\link{assign_binding_regions}}.
#' @return Template data frame with assigned binding regions.
#' @export
#' @keywords internal
assign_binding_regions.character <- function(template.df, fw, rev, optimize.region = FALSE,
                                             primer.length = 20, gap.char = "-",
                                             expressed.fw = NULL, expressed.rev = NULL, reading.frame = NULL,
                                             coding.start = NULL, coding.end = NULL, regions = NULL) {
    fw.df <- read_leaders(fw, "fw", gap.character = gap.char)
    rev.df <- read_leaders(rev, "rev", gap.character = gap.char)
    uni.leaders <- unify_leaders(fw.df, rev.df, template.df, gap.char)
    template.df <- get_leader_exon_regions(template.df, uni.leaders)
    return(set_coding_columns(
        template.df, expressed.fw, expressed.rev,
        reading.frame, coding.start, coding.end
    ))
}
