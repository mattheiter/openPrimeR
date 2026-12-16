# Reading primers (split from primers.R, E9-34).

#' Read Primers from FASTA or CSV Files
#'
#' Reads one or multiple files with primer sequences, in FASTA or in CSV format.
#' The directions of FASTA primers come from tags in the names (\code{_fw},
#' \code{_rev} and the common variants) or from the argument \code{direction}.
#'
#' @param fname Character vector providing either a single or multiple
#' paths to FASTA or CSV files.
#' @param fw.id For FASTA input, the identifier for forward primers in the FASTA
#' headers.
#' @param rev.id For FASTA input, the identifier for reverse primers in the
#' FASTA headers.
#' @param merge.ambig Indicates whether similar primers should be merged
#' ("merge") using IUPAC ambiguity codes or whether primers should
#' be disambiguated ("unmerge").
#' By default \code{merge.ambig} is set to "none", leaving primers as they are.
#' @param max.degen A scalar numeric providing the maximum
#' allowed degeneracy for merging primers if
#' \code{merge.ambig} is set to "merge".
#' Degeneracy is defined by the number of disambiguated sequences
#' that are represented by a degenerate primer.
#' @param template.df An object of class \code{Templates}.
#' If \code{template.df} is provided for \code{read_primers} then the primers
#' are checked
#' for restriction sites upon input; otherwhise they are not checked.
#' @param adapter.action The action to be performed when \code{template.df} is
#' provided for identifying adapter sequences.
#' Either "warn" to issue warning about adapter sequences or
#' "rm" to remove identified adapter sequences. The default is "warn".
#' @param sample.name An identifier for the input primers.
#' @param updateProgress Deprecated: a progress callback of the Shiny frontend,
#' which is no longer maintained. \code{NULL} by default.
#' @param direction For a FASTA file whose primers all have the same direction:
#' \code{"fw"} or \code{"rev"}. The names need no direction tags then.
#' \code{NULL} (default) reads the directions from the names.
#' @param partner Whether the primers of the file are partners: primers that are
#' in the reaction but bind outside the templates, such as a reverse primer in
#' the constant region (see the section on partner primers). \code{FALSE} by
#' default; a CSV file can also name them in a column \code{Partner}.
#' @section Partner primers:
#' A partner is flagged by the column \code{Partner} (\code{TRUE}) of a
#' \code{Primers} object. It is not evaluated for coverage, and a design never
#' selects, replaces, merges or drops it. It counts for cross dimers,
#' self dimers, hairpins and for binding in the templates, which is reported as
#' off target. Every coverage assumes that the partners bind: openPrimeR does
#' not check this, since their target is not in the templates. To check it,
#' append the region to the templates and give the primer without the flag. The
#' melting temperature of a partner does not influence a design; a warning says
#' if it differs from that of the set by more than the settings allow within a
#' set (\code{melting_temp_diff}). Add partners to a set with \code{rbind()},
#' or give them to \code{\link{design_primers}} as \code{partners}. A CSV
#' file keeps the flag; a FASTA file does not.
#' @rdname read_primers
#' @name read_primers
#' @aliases read_primers
#' @details
#' When loading primers via \code{read_primers}, the input arguments
#' \code{fw.id}, \code{rev.id}, \code{merge.ambig}, and \code{max.degen}
#' are only used for loading primers from a FASTA file.
#' In this case, please ensure that \code{fw.id} and
#' \code{rev.id} are set according to the keywords indicating
#' the primer directionalities in the FASTA file.
#' When loading primers from a CSV file, the format of the file should adhere
#' to the structure defined by the \code{\link{Primers}} class. A simple table
#' suffices: the column \code{ID} and the column \code{Forward} and/or
#' \code{Reverse}, or \code{Sequence} with \code{Direction} (\code{fw} or
#' \code{rev}). The other columns are derived (also by the \code{Primers}
#' constructor), and the templates of \code{read_templates} need the columns
#' \code{ID} and \code{Sequence} and have no binding region.
#'
#' Names that end in a common tag (\code{_F}, \code{_R}, \code{_for}, \code{_fwd},
#' \code{_reverse}, in any case) are recognised when \code{fw.id} and
#' \code{rev.id} keep their defaults; tags that you give are taken literally.
#' For a FASTA file whose primers all have the same direction, set
#' \code{direction} to \code{"fw"} or \code{"rev"}; the names need no tags then.
#'
#' @return \code{read_primers} returns a single object of class \code{Primers}
#' if a single input file is provided or a list of such objects if multiple
#' files are provided.
#' @export
#' @examples
#'
#' primer.fasta <- example_file("IGHV/Ippolito2012.fasta")
#' primer.df <- read_primers(primer.fasta, "_fw", "_rev")
#' # Read multiple FASTA files
#' fasta.files <- list.files(
#'     system.file("extdata", "IMGT_data", "primers",
#'         "IGHV",
#'         package = "openPrimeR"
#'     ),
#'     pattern = "*\\.fasta",
#'     full.names = TRUE
#' )[1:3]
#' primer.data <- read_primers(fasta.files)
#' # Read primers from a CSV file
#' primer.csv <- example_file("IGL_openPrimeR2017.csv")
#' primer.df <- read_primers(primer.csv)
#' # Read multiple primer CSV files
#' primer.files <- list.files(
#'     path = system.file("extdata", "IMGT_data", "comparison",
#'         "primer_sets", "IGH",
#'         package = "openPrimeR"
#'     ),
#'     pattern = "*\\.csv", full.names = TRUE
#' )[1:3]
#' primer.data <- read_primers(primer.files)
#' # Read a mixture of FASTA/CSV files:
#' mixed.primers <- c(primer.fasta, primer.csv)
#' primer.data <- read_primers(mixed.primers)
#' # A simple table with an ID and a sequence is enough
#' simple <- tempfile(fileext = ".csv")
#' write.csv(data.frame(ID = c("A", "B"),
#'     Forward = c("ACGTACGTACGTACGTACGT", "GGGTTTACGATCGATCGATC")),
#'     simple, row.names = FALSE)
#' primer.df <- read_primers(simple)
read_primers <- function(fname, fw.id = "_fw", rev.id = "_rev",
                         merge.ambig = c("none", "merge", "unmerge"),
                         max.degen = 16, template.df = NULL,
                         adapter.action = c("warn", "rm"), sample.name = NULL,
                         updateProgress = NULL, direction = NULL,
                         partner = FALSE) {
    deprecate_progress(updateProgress)
    if (!isTRUE(partner) && !isFALSE(partner)) {
        stop("'partner' must be TRUE or FALSE.", call. = FALSE)
    }
    # the default tags also accept the common ones; given tags are taken as given
    common.tags <- missing(fw.id) && missing(rev.id)
    if (!is.null(direction)) {
        direction <- match.arg(direction, c("fw", "rev"))
    }
    adapter.action <- match.arg(adapter.action)
    if (is.function(updateProgress)) {
        detail <- "Reading primers"
        updateProgress(1 / 2, detail, "inc")
    }
    if (length(fname) > 1) {
        # load multiple primer FASTA/CSV files
        primers <- read_primers_multiple(fname,
            fw.id = fw.id,
            rev.id = rev.id, merge.ambig = merge.ambig, max.degen = max.degen,
            template.df = template.df,
            adapter.action = adapter.action, sample.name = sample.name,
            updateProgress = updateProgress, direction = direction,
            common.tags = common.tags
        )
    } else {
        # load a single primer set from FASTA/CSV
        primers <- read_primers_single(fname,
            fw.id = fw.id, rev.id = rev.id,
            merge.ambig = merge.ambig, max.degen = max.degen,
            template.df = template.df,
            adapter.action = adapter.action, sample.name = sample.name,
            updateProgress = updateProgress, direction = direction,
            common.tags = common.tags
        )
    }
    if (partner) {
        primers <- flag_partners(primers)
    }
    return(primers)
}
read_primers_single <- function(primer.location, fw.id = "_fw", rev.id = "_rev",
                                merge.ambig = c("none", "merge", "unmerge"),
                                max.degen = 16, template.df = NULL,
                                adapter.action = c("warn", "rm"), sample.name = NULL,
                                updateProgress = NULL, direction = NULL,
                                common.tags = FALSE) {
    if (!file.exists(primer.location)) {
        stop("No file found at specified location: ", primer.location)
    }
    # load the primers and at the same time determine whether it's FASTA/CSV input
    primers <- try(my_read_fasta(
        primer.location,
        tolower(names(IUPAC_CODE_MAP))
    ), silent = TRUE)
    if (is(primers, "try-error")) {
        # let's try to read as CSV
        fasta.error <- attr(primers, "condition")
        primers <- try(read_primers_csv(primer.location), silent = TRUE)
        if (is(primers, "try-error")) {
            csv.error <- attr(primers, "condition")
            stop("Could not read the file as FASTA or CSV. ",
                "The FASTA reader reported: ", conditionMessage(fasta.error),
                ".\n The CSV reader reported: ", conditionMessage(csv.error))
        } else {
            # it's a CSV:
            ext <- "csv"
        }
    } else {
        # it's a FASTA:
        ext <- "fasta"
    }
    if (ext == "csv") {
        # nothing to change in the input
    } else if (ext == "fasta") {
        # sanitize the input
        if (length(primers) == 0) {
            return(NULL)
        }
        if (is.function(updateProgress)) {
            detail <- "Annotating primers"
            updateProgress(1 / 2, detail, "inc")
        }
        primer.seqs <- vapply(primers, function(x) paste(tolower(x), collapse = ""), character(1))
        headers <- sapply(primers, function(x) attr(x, "Annot"))
        if (length(sample.name) == 0) {
            # use fasta name without file ending as sample name
            sample.name <- sub("^([^.]*).*", "\\1", basename(primer.location))
        }
        # create Primers object:
        primers <- read_primers_internal(
            primer.seqs, headers, fw.id, rev.id,
            merge.ambig, max.degen, sample.name,
            direction = direction, common.tags = common.tags
        )
    } else {
        stop("Unknown filetype.")
    }
    if (!is.null(template.df)) {
        # check for restriction sites if template.df was inputted
        sites <- check_restriction_sites(primers, template.df,
            adapter.action,
            updateProgress = updateProgress
        )
    }
    return(primers)
}
# The common direction tags at the end of a name become '_fw' and '_rev', so
# that the names are the same as for the default tags. Names that contain the
# default tags are left as they are.
normalize_direction_tags <- function(headers) {
    plain <- headers
    sep <- "[_.|[:space:]-]"
    fw <- paste0("^(.*)", sep, "(fw|fwd|for|forward|f|sense)[[:space:]]*$")
    rev <- paste0("^(.*)", sep, "(rev|reverse|r|antisense)[[:space:]]*$")
    todo <- !grepl("_(fw|rev)([^[:alpha:]]|$)", headers)
    is.fw <- todo & grepl(fw, plain, ignore.case = TRUE, perl = TRUE)
    is.rev <- todo & !is.fw & grepl(rev, plain, ignore.case = TRUE, perl = TRUE)
    headers[is.fw] <- sub(fw, "\\1_fw", plain[is.fw], ignore.case = TRUE,
        perl = TRUE)
    headers[is.rev] <- sub(rev, "\\1_rev", plain[is.rev], ignore.case = TRUE,
        perl = TRUE)
    headers
}
#' Input of Multiple Primer Sets.
#'
#' Reads multiple CSV files representing stored objects of class \code{Primers}.
#'
#' @param filenames The paths to multiple primer CSV/FASTA files.
#' @return A list containing objects of class \code{Primers}.
#' @keywords internal
read_primers_multiple <- function(filenames, fw.id, rev.id, merge.ambig,
                                  max.degen, template.df, adapter.action,
                                  sample.name, updateProgress, direction = NULL,
                                  common.tags = FALSE) {
    data <- lapply(filenames, function(x) {
        read_primers_single(x,
            fw.id = fw.id,
            rev.id = rev.id, merge.ambig = merge.ambig,
            max.degen = max.degen, template.df = template.df,
            adapter.action = adapter.action, sample.name = sample.name,
            updateProgress = updateProgress, direction = direction,
            common.tags = common.tags
        )
    })
    # annotate names of list/make 'Run' identifiers unique:
    data <- set_run_names(data, filenames)
    return(data)
}
set_run_names <- function(data, filenames = NULL) {
    # annotate names of list using set run identifiers
    if (length(data) == 0) {
        return(data)
    }
    if (length(filenames) != 0) {
        # filenames are available -> use stripped filename for empty files
        run.names <- sub("^([^.]*).*", "\\1", basename(filenames))
    } else {
        run.names <- rep("Unknown", length(data))
    }
    non.empty.idx <- which(unlist(lapply(data, nrow)) != 0)
    # use stored run identifier for non-empty files:
    run.names[non.empty.idx] <- sapply(data[non.empty.idx], function(x) x$Run[1])
    # ensure that run names are unique
    run.names <- make.unique(run.names, sep = "-")
    names(data) <- run.names
    # update run names in the loaded primer sets that aren't empty
    for (i in seq_along(non.empty.idx)) {
        data[[non.empty.idx[i]]]$Run <- run.names[non.empty.idx[i]]
    }
    return(data)
}
#' Read Primer CSV File.
#'
#' Reads a primer data frame stored in a CSV file.
#'
#' @param file The path to a csv file containing the primer data.
#' @return A \code{Primers} object, an instance of a data frame.
#' @keywords internal
read_primers_csv <- function(file) {
    # turn some columns from integer to char if necessary
    # (column with a single number will be interpreted as
    # numeric otherwise) ...
    if (!file.exists(file)) {
        stop("Primer CSV file at '", file, "' could not be found.")
    }
    # character columns:
    fix.cvg.cols.constrained <- c(
        "Relative_Forward_Binding_Position_Start_fw", "Relative_Forward_Binding_Position_End_fw",
        "Relative_Forward_Binding_Position_Start_rev", "Relative_Forward_Binding_Position_End_rev",
        "Relative_Reverse_Binding_Position_Start_fw", "Relative_Reverse_Binding_Position_End_fw",
        "Relative_Reverse_Binding_Position_Start_rev", "Relative_Reverse_Binding_Position_End_rev",
        "Covered_Seqs", "Binding_Position_Start_rev", "Binding_Position_End_rev",
        "Binding_Position_Start_fw", "Binding_Position_End_fw", "Binding_Region_Allowed",
        "Nbr_of_mismatches_fw", "Nbr_of_mismatches_rev", "Binding_Region_Allowed_fw",
        "Mismatch_pos_fw", "Mismatch_pos_rev", "Binding_Region_Allowed_rev"
    )
    off.fix.cvg.cols.constrained <- paste0("Off_", fix.cvg.cols.constrained)
    fix.cvg.cols.constrained <- c(fix.cvg.cols.constrained, off.fix.cvg.cols.constrained)
    fix.cvg.cols.basic <- paste0("Basic_", fix.cvg.cols.constrained)
    fix.cvg.cols <- c(fix.cvg.cols.constrained, fix.cvg.cols.basic)
    fix.cols <- c(
        fix.cvg.cols,
        # coverage constraints:
        c(
            "terminal_mismatch_pos", "annealing_DeltaG",
            "stop_codon", "substitution",
            "Forward", "Reverse", "constraints_passed_T", "Direction", "Run"
        )
    )
    numeric.fix.cols <- c("primer_length_fw", "primer_length_rev")
    factor.fix.cols <- c("ID", "Identifier")
    p <- try(read.csv(file, stringsAsFactors = FALSE, row.names = NULL), silent = TRUE)
    if (is(p, "try-error")) {
        msg <- paste0(
            "The csv file: '", file, "' does not seem to represent a valid object of class 'Primers'",
            " Please ensure the correct format of the file!"
        )
        my_error("TemplateFormatIncorrect", msg)
    }
    for (i in seq_len(ncol(p))) {
        if (colnames(p)[i] %in% fix.cols) {
            p[, colnames(p)[i]] <- as.character(p[, colnames(p)[i]])
            na.idx <- which(is.na(p[, colnames(p)[i]]))
            if (length(na.idx) != 0) {
                # replace NA's in char cols with empty string:
                p[na.idx, colnames(p)[i]] <- ""
            }
        } else if (colnames(p)[i] %in% numeric.fix.cols) {
            p[, colnames(p)[i]] <- as.numeric(p[, colnames(p)[i]])
        } else if (colnames(p)[i] %in% factor.fix.cols) {
            p[, colnames(p)[i]] <- factor(p[, colnames(p)[[i]]],
                levels = p[, colnames(p)[[i]]]
            )
        }
    }
    if (!"Run" %in% colnames(p)) {
        run <- sub("^([^.]*).*", "\\1", basename(file))
    } else {
        run <- "Primers"
    }
    p <- try(Primers(complete_primer_table(p, run = run)), silent = TRUE)
    if (is(p, "try-error")) {
        my_error(
            "TemplateFormatIncorrect",
            paste0(
                "The loaded primer csv data from the file '",
                file, "' did not represent a valid 'Primers' object: ",
                conditionMessage(attr(p, "condition")),
                " Please check your input!"
            )
        )
    }
    return(p)
}


#' Internal Function for Reading Primers
#'
#' Reads the given primer sequences into a data frame.
#'
#' @param primer.seqs Primer sequences.
#' @param headers Headers of the primer FASTA file.
#' @param fw.id Identifier of forward primers in the headers.
#' @param rev.id Identifier of reverse primers in the headers.
#' @param merge.ambig Should ambiguous primers be merged?
#' @param max.degen Maximum allowed degeneracy
#' @return A data frame with primer sequences.
#' @keywords internal
read_primers_internal <- function(
  primer.seqs, headers, fw.id, rev.id, merge.ambig = c("none", "merge", "unmerge"),
  max.degen, sample.name, direction = NULL, common.tags = FALSE
) {
    merge.ambig <- match.arg(merge.ambig)
    mode <- "default"
    if (length(primer.seqs) == 0) {
        return(NULL)
    }
    if (!is.null(direction)) {
        # one direction for the whole file: the names need no tag
        fw.id <- "_fw"
        rev.id <- "_rev"
        tag <- if (direction == "fw") fw.id else rev.id
        untagged <- !grepl(tag, headers, fixed = TRUE)
        headers[untagged] <- paste0(headers[untagged], tag)
    } else if (common.tags) {
        headers <- normalize_direction_tags(headers)
    }
    if (!is.null(direction)) {
        # nothing to guess
    } else if (fw.id == "" && rev.id == "") {
        # assume only fw primers are present
        fw.id <- "_fw"
        rev.id <- NA
        headers <- paste(headers, fw.id, sep = "")
        my_warning("NotifyPrimersMissingKeyword", "No keywords provided for primer directionalities. Primers were assumed to be sense primers.")
    } else if (fw.id == "" && rev.id != "") {
        # rev id is given -> assume complement of rev hits are forward primers
        my_warning("NotifyPrimersMissingKeyword", "A keyword was provided only for reverse primers. All primers without the reverse keyword were assumed to be forward primers.")
        mode <- "guess_forward"
        fw.id <- NA
    } else if (fw.id != "" && rev.id == "") {
        my_warning("NotifyPrimersMissingKeyword", "A keyword was provided only for forward primers. All primers without the forward keyword were assumed to be reverse primers.")
        mode <- "guess_reverse"
        rev.id <- NA
    }
    dirs <- rep(NA, length(headers))
    dir.fw.idx <- NULL
    dir.rev.idx <- NULL
    if (mode != "guess_forward") {
        dir.fw.idx <- grep(fw.id, headers, fixed = TRUE)
    } else {
        dir.fw.idx <- setdiff(seq_along(headers), grep(rev.id, headers, fixed = TRUE))
    }
    if (mode != "guess_reverse") {
        dir.rev.idx <- grep(rev.id, headers, fixed = TRUE)
    } else {
        dir.rev.idx <- setdiff(seq_along(headers), grep(fw.id, headers, fixed = TRUE))
    }
    if (length(intersect(dir.fw.idx, dir.rev.idx) != 0)) {
        msg <- "Direction annotation is not distinct. Please use distinct keywords."
        my_error("NotifyPrimersNoDirection", msg)
    }
    dirs[dir.fw.idx] <- "Forward" # names of columns
    dirs[dir.rev.idx] <- "Reverse"
    use.idx <- seq_along(headers)
    if (any(is.na(dirs))) {
        unknown <- headers[which(is.na(dirs))]
        shown <- if (length(unknown) > 6) {
            c(utils::head(unknown, 6), paste("and", length(unknown) - 6, "more"))
        } else unknown
        msg <- paste0(
            "Nothing was read: the direction of ", length(unknown), " of ",
            length(headers), " primers is not known from their names (",
            paste(shown, collapse = ", "), "). Either end the names with ",
            "'_fw' or '_rev' (also recognised: _F, _R, _for, _fwd, _reverse), ",
            "or give 'direction = \"fw\"' or 'direction = \"rev\"' for a file ",
            "with primers of one direction, or the tags in the names with ",
            "'fw.id' and 'rev.id'."
        )
        my_error("NotifyPrimersNoDirection", msg)
    }
    p.df <- data.frame(
        Header = headers, Direction = dirs, Sequence = primer.seqs,
        Seq_Length = nchar(primer.seqs), stringsAsFactors = FALSE
    )[use.idx, ]
    rownames(p.df) <- NULL
    # try to match identifiers of primers: a tag at the end of a name is not
    # part of the identifier, but a tag inside a name (IGHV7-1_fw_01) is
    h <- sub(">", "", headers[use.idx])
    cut_tag <- function(h, tag) {
        if (is.na(tag)) {
            return(h)
        }
        ends <- endsWith(h, tag)
        h[ends] <- substr(h[ends], 1, nchar(h[ends]) - nchar(tag))
        h
    }
    p.df$ID <- cut_tag(cut_tag(h, fw.id), rev.id)
    p.df$Cut <- p.df$ID != h
    cut.fw <- stats::setNames(p.df$Cut[p.df$Direction == "Forward"],
        p.df$ID[p.df$Direction == "Forward"])
    cut.rev <- stats::setNames(p.df$Cut[p.df$Direction == "Reverse"],
        p.df$ID[p.df$Direction == "Reverse"])
    # check that every sample has non-duplicate fw/rev primer
    key <- paste(p.df$ID, p.df$Direction, sep = "\r")
    duplicated.ids <- sort(unique(p.df$ID[duplicated(key)]))
    if (length(duplicated.ids) != 0) {
        # duplicated directions found
        warn <- paste(
            "Found primers with duplicate directions! The following primers were affected:\n",
            paste(duplicated.ids, collapse = "\n", sep = "")
        )
        my_error("PrimersDuplicateDirections", warn)
    }
    # wide format, one row per identifier in the order of the input, one column
    # per direction (Forward, Reverse), missing sequences NA
    ids <- unique(p.df$ID)
    wide <- data.frame(ID = ids, stringsAsFactors = FALSE)
    for (direction in sort(unique(p.df$Direction))) {
        wide[[direction]] <- p.df$Sequence[match(paste(ids, direction,
            sep = "\r"
        ), key)]
    }
    p.df <- wide
    # replace missing primers with ''
    p.df[is.na(p.df)] <- ""
    # if one direction is not present -> set it
    dir.mode <- "both"
    if (!"Forward" %in% colnames(p.df)) {
        dir.mode <- "rev"
        p.df$Forward <- ""
    }
    if (!"Reverse" %in% colnames(p.df)) {
        dir.mode <- "fw"
        p.df$Reverse <- ""
    }
    if (merge.ambig == "merge") {
        deprecate_v2(
            "'merge.ambig = \"merge\"'",
            "Merge primers outside of openPrimeR if needed."
        )
        p.df <- merge.ambig.primers(p.df, dir.mode, max.degen)
        # message(p.df) disambiguate primers with ambiguities
    } else if (merge.ambig == "unmerge") {
        p.df <- disambiguate_primers(p.df)
    }
    # annotate direction of primers:
    directions <- ifelse(nchar(p.df$Forward) != 0 & nchar(p.df$Reverse) != 0, "both",
        ifelse(nchar(p.df$Forward) != 0, "fw", "rev")
    )
    p.df <- cbind(
        Identifier = paste(seq_len(nrow(p.df)), directions, sep = ""),
        ID = p.df$ID, p.df[, c("Forward", "Reverse")],
        primer_length_fw = nchar(p.df$Forward),
        primer_length_rev = nchar(p.df$Reverse),
        Direction = directions,
        Degeneracy_fw = sequence_degeneracies(p.df$Forward),
        Degeneracy_rev = sequence_degeneracies(p.df$Reverse),
        Run = sample.name,
        stringsAsFactors = FALSE
    )
    sel <- which(p.df$Direction == "fw")
    if (length(sel) != 0 && !is.na(fw.id)) {
        cut <- cut.fw[as.character(p.df$ID[sel])]
        p.df$ID[sel] <- paste0(p.df$ID[sel], ifelse(cut %in% TRUE, fw.id, ""))
    }
    sel <- which(p.df$Direction == "rev")
    if (length(sel) != 0 && !is.na(rev.id)) {
        cut <- cut.rev[as.character(p.df$ID[sel])]
        p.df$ID[sel] <- paste0(p.df$ID[sel], ifelse(cut %in% TRUE, rev.id, ""))
    }
    p.df$ID <- factor(p.df$ID, levels = p.df$ID)
    p.df$Identifier <- factor(p.df$Identifier, levels = p.df$Identifier)
    p.df <- Primers(p.df) # create Primers object
    return(p.df)
}
#' Disambiguation of Primers.
#'
#' Disambiguates ambiguous primer sequences into all possible sequences.
#'
#' @param p.df Primer data frame.
#' @return Data frame with disambiguated primers.
#' @keywords internal
disambiguate_primers <- function(p.df) {
    f <- convert_from_iupac(p.df$Forward)
    r <- convert_from_iupac(p.df$Reverse)
    # combine
    combis <- lapply(seq_along(f), function(x) expand.grid(f[[x]], r[[x]], stringsAsFactors = FALSE))
    identifiers <- unlist(lapply(seq_along(combis), function(x) {
        paste(p.df$ID[x],
            "_", seq_len(nrow(combis[[x]])),
            sep = ""
        )
    }))
    df <- do.call(rbind, combis)
    new.df <- data.frame(
        ID = identifiers, Forward = df[, 1], Reverse = df[, 2],
        stringsAsFactors = FALSE
    )
    # message(new.df) message(class(new.df$Forward))
    return(new.df)
}
