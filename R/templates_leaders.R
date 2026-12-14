# Leader regions of templates and IMGT parsing (split from templates.R, E9-34).

#' Ungapping of Sequences.
#'
#' Removes gaps from the input sequences.
#'
#' @param seqs The input character vector with sequences
#' @param gap.char The character used to represent gaps.
#' @return \code{seqs} with gaps removed.
#' @keywords internal
ungap_sequence <- function(seqs, gap.char = "-") {
    seqs <- gsub(gap.char, "", seqs, fixed = TRUE)
    return(seqs)
}
binding_interval_ungapped <- function(template.df, start, end, gap.char) {
    # adjust the binding positions with gaps to those without gaps
    # gap count from start of seq until the end of the allowed region
    # a start on a gap is the next residue: count the gaps before the start
    gaps_until <- function(position) {
        vapply(strsplit(substring(template.df$InputSequence, 1, position),
            split = ""), function(x) sum(x == gap.char), numeric(1))
    }
    gap.count.before <- gaps_until(start - 1)
    gap.count.until.end <- gaps_until(end)
    start <- start - gap.count.before
    end <- end - gap.count.until.end
    return(list(start, end))
}
#' Retrieval of Binding Regions
#'
#' Retrives information about individual binding regions.
#'
#' @param template.df Template data frame.
#' @param direction Identify forward and reverse.
#' @param start Start positions.
#' @param end End positions.
#' @param gap.char The character for gaps in alignments.
#' @param init.from.leader Whether the binding regions are initialized
#'        from leader sequences.
#' @return Data frame with information on allowed binding regions.
#' @keywords internal
retrieve_leader_region <- function(template.df, direction = c("fw", "rev"), start, end, gap.char,
                                   init.from.leader) {
    if (length(start) == 0 || length(end) == 0) {
        return(NULL)
    }
    if (length(direction) == 0) {
        stop("Please provide the 'direction' argument.")
    }
    direction <- match.arg(direction)
    if (length(start) == 1 && length(end) == 1) {
        # start and end refer to intervals (uniform range)
        start <- rep(start, nrow(template.df))
        end <- rep(end, nrow(template.df))
    } # otherwise: regions are already ok in the input.
    if (direction == "rev" && !init.from.leader) {
        # only for uniform binding regions: need to change the interpretation of rev positions
        ori.start <- start
        start <- nchar(template.df$InputSequence) - end + 1
        end <- nchar(template.df$InputSequence) - ori.start + 1
    }
    # store start/end in possibly gappy input
    ali.start <- start
    ali.end <- end
    # gap count from start of seq until the end of the allowed region
    # adjust binding region in the ungapped sequence according to the number of gaps in between
    new.interval <- binding_interval_ungapped(template.df, start, end, gap.char)
    # work with start/end in ungapped seqs
    start <- new.interval[[1]]
    end <- new.interval[[2]]
    # use the ungapped sequences now to work on the correct positions
    leader <- substring(template.df$Sequence, start, end)
    # deal with incorrect positions
    idx <- which(start < 0 & end < 0) # interval is not in range -> no leader available
    if (length(idx) != 0) {
        start[idx] <- NA
        end[idx] <- NA
    }
    idx <- which(end < 0) # only end is too small
    if (length(idx) != 0) {
        end[idx] <- 0 # no leader available
    }
    idx <- which(start < 0) # only start is too early
    if (length(idx) != 0) {
        start[idx] <- 1
    }
    idx <- which(unlist(lapply(seq_along(end), function(x) {
        end[x] > (nchar(template.df$Sequence[x]) +
            1) && start[x] > (nchar(template.df$Sequence[x]) + 1)
    })))
    if (length(idx) != 0) {
        # not in the defined range
        end[idx] <- NA
        start[idx] <- NA
    }
    idx <- which(unlist(lapply(seq_along(start), function(x) start[x] > (1 + nchar(template.df$Sequence[x]))))) # only start is larger than the range
    if (length(idx) != 0) {
        start[idx] <- 0
        end[idx] <- 0
    }
    idx <- which(unlist(lapply(seq_along(end), function(x) end[x] > (1 + nchar(template.df$Sequence[x]))))) # only end is larger than the range
    if (length(idx) != 0) {
        end[idx] <- nchar(template.df$Sequence)[idx]
    }
    df <- build_leader_df(direction, leader, start, end, ali.start, ali.end)
    return(df)
}
#' Building of Leader Data Frame.
#'
#' Constructs the leader data frame.
#'
#' @param direction The primer direction for which we are annotating binding regions.
#' @param leader The binding region sequence.
#' @param start The start positions of the binding region.
#' @param end The end positions of the binding region.
#' @param ali.start The start positions of the binding region in the aligned input.
#' @param ali.end The end positions of the binding region in the aligned input.
#' @return A data frame with binding region information.
#' @keywords internal
build_leader_df <- function(direction = c("fw", "rev"), leader, start, end,
                            ali.start, ali.end) {
    if (length(direction) == 0) {
        stop("Please provide the 'direction' argument.")
    }
    direction <- match.arg(direction)
    # initial: stored such that binding range can be modified later in relation to initial configuration
    df <- data.frame(
        Allowed_fw = character(length(leader)), # binding region string
        Allowed_rev = character(length(leader)),
        # binding region intervals:
        Allowed_Start_fw = numeric(length(start)),
        Allowed_Start_rev = numeric(length(start)),
        Allowed_End_fw = numeric(length(end)),
        Allowed_End_rev = numeric(length(end)),
        # the binding region in gapped sequence positions from alignemnts
        Allowed_Start_fw_ali = numeric(length(start)),
        Allowed_Start_rev_ali = numeric(length(start)),
        Allowed_End_fw_ali = numeric(length(end)),
        Allowed_End_rev_ali = numeric(length(end)),
        # initial: the initially specified binding region (without gaps)
        Allowed_Start_fw_initial = numeric(length(start)),
        Allowed_Start_rev_initial = numeric(length(start)),
        Allowed_End_fw_initial = numeric(length(end)),
        Allowed_End_rev_initial = numeric(length(end)),
        # initial positions in aligned input:
        Allowed_Start_fw_initial_ali = numeric(length(start)),
        Allowed_Start_rev_initial_ali = numeric(length(start)),
        Allowed_End_fw_initial_ali = numeric(length(end)),
        Allowed_End_rev_initial_ali = numeric(length(end)),
        stringsAsFactors = FALSE
    )
    if (direction == "rev") {
        df$Allowed_rev <- leader
        df$Allowed_Start_rev <- start
        df$Allowed_End_rev <- end
        df$Allowed_Start_rev_ali <- ali.start
        df$Allowed_End_rev_ali <- ali.end
        df$Allowed_Start_rev_initial <- df$Allowed_Start_rev
        df$Allowed_End_rev_initial <- df$Allowed_End_rev
        df$Allowed_Start_rev_initial_ali <- df$Allowed_Start_rev_ali
        df$Allowed_End_rev_initial_ali <- df$Allowed_End_rev_ali
    } else {
        df$Allowed_fw <- leader
        df$Allowed_Start_fw <- start
        df$Allowed_End_fw <- end
        df$Allowed_Start_fw_ali <- ali.start
        df$Allowed_End_fw_ali <- ali.end
        df$Allowed_Start_fw_initial <- df$Allowed_Start_fw
        df$Allowed_End_fw_initial <- df$Allowed_End_fw
        df$Allowed_Start_fw_initial_ali <- df$Allowed_Start_fw_ali
        df$Allowed_End_fw_initial_ali <- df$Allowed_End_fw_ali
    }
    # we return only the modified binding direction such that
    # previous settings in template.df are not overwritten:
    sel.cols <- grepl(direction, colnames(df))
    df <- df[, sel.cols]
    return(df)
}
#' Uniform Binding Ranges.
#'
#' Creates uniform binding regions for all templates.
#'
#' @param fw.interval Binding region for forward templates.
#' @param rev.interval Binding region for reverse templates.
#' @param template.df Template data frame.
#' @param gap.char The character for gaps in alignments.
#' @return Data frame with binding region information.
#' @keywords internal
create_uniform_leaders <- function(fw.interval, rev.interval, template.df, gap.char) {
    if (length(fw.interval) == 0 && length(rev.interval) == 0) {
        warning("No fw/rev intervals were specified for specifying a uniform binding range.")
    }
    if (length(fw.interval) == 2) {
        if (fw.interval[1] > fw.interval[2]) {
            stop("Forward binding region was no proper interval.")
        }
    } else if (length(fw.interval) > 0) {
        stop("Forward binding region was no proper interval.")
    }
    if (length(rev.interval) == 2) {
        if (rev.interval[1] > rev.interval[2]) {
            stop("Reverse binding region was no proper interval.")
        }
    } else if (length(rev.interval) > 0) {
        stop("Reverse binding region was no proper interval.")
    }
    fw.leaders <- retrieve_leader_region(template.df, "fw", fw.interval[1], fw.interval[2], gap.char, FALSE)
    rev.leaders <- retrieve_leader_region(template.df, "rev", rev.interval[1], rev.interval[2], gap.char, FALSE)
    if (length(fw.leaders) == 0) {
        result <- rev.leaders
    } else if (length(rev.leaders) == 0) {
        result <- fw.leaders
    } else {
        result <- cbind(
            fw.leaders[, grep("_fw", colnames(fw.leaders))],
            rev.leaders[, grep("_rev", colnames(rev.leaders))]
        )
    }
    col.order <- c(
        "Allowed_Start_fw", "Allowed_End_fw", "Allowed_Start_rev", "Allowed_End_rev",
        "Allowed_fw", "Allowed_rev"
    )
    all.cols <- c(col.order[col.order %in% colnames(result)], setdiff(
        colnames(result),
        col.order
    ))
    result <- result[, all.cols]
    return(result)
}
#' Add Uniform Binding Regions.
#'
#' Augments a template data frame with uniform binding regions.
#'
#' @param lex.seq Template data frame
#' @param leaders Data frame with uniform binding regions.
#' @return Template data frame with updated binding regions.
#' @keywords internal
add_uniform_leaders_to_seqs <- function(lex.seq, leaders) {
    result <- lex.seq
    if ("TemplateIdentifier" %in% colnames(leaders)) {
        # need to map from leader annotation to templates
        m <- match(leaders$TemplateIdentifier, lex.seq$Identifier)
    } else {
        # leader annotation is not a subset of the templates
        m <- seq_len(nrow(leaders))
    }
    for (i in colnames(leaders)) {
        result[m, i] <- leaders[, i]
    }
    return(result)
}
#' Read Individual Binding Regions
#'
#' Reads individual binding regions into a data frame.
#'
#' @param fasta.file Path to a FASTA file with binding regions.
#' @param direction String identifying whether the FASTA file
#' contains information pertaining to the binding region of forward
#' or reverse primers.
#' @param rm.keywords A vector of keywords that are used to remove templates whose headers contain any of the keywords.
#' @param gap.character The character for indicating gaps in sequences.
#' @return A data frame with individual binding regions.
#' @keywords internal
read_leaders <- function(fasta.file, direction = c("fw", "rev"), rm.keywords = NULL, gap.character) {
    if (length(fasta.file) == 0) {
        return(NULL)
    }
    d <- read_sequences(fasta.file, gap.character)
    if (direction == "fw") {
        colnames(d)[which(colnames(d) == "Sequence")] <- "Allowed_fw"
    } else {
        colnames(d)[which(colnames(d) == "Sequence")] <- "Allowed_rev"
    }
    if (length(rm.keywords) != 0) {
        d <- remove_seqs_by_keyword(d, rm.keywords)
    }
    return(d)
}
#' Parser for IMGT Groups.
#'
#' Parses IMGT group information contained in FASTA headers.
#'
#' @param IDs Group information strings to be parsed.
#' @return Data frame with structured group information.
#' @keywords internal
parse_IMGT_gene_groups <- function(IDs) {
    # regexp: (gene)-(subgroup)-(localization in the locus)-(extracted_labels)
    exp <- "([^-]+)-(.+)(\\*[^\\|]+)"
    # some genes are ORs (orphons) -> still the same gene group?  orphons appear
    # outside the main genetic loci but are still assigned to groups ..  clan
    # annotations: clan1: ighv1, ighv5, ighv7
    idx <- match_groups(IDs, exp)
    if (any(apply(idx, 1, is.na))) {
        # at least one entry not in IMGT format
        return(NULL)
    }
    # remove OR annotation from GeneGroup
    colnames(idx) <- c("Full", "Gene", "Subgroup", "Allele")
    s <- strsplit(idx[, "Gene"], split = "/")
    g <- sapply(s, function(x) x[1])
    idx[, "Gene"] <- g
    # remove localization from Subgroup
    s <- strsplit(idx[, "Subgroup"], split = "-")
    g <- sapply(s, function(x) x[1])
    idx[, "Subgroup"] <- g
    identifier <- paste(idx[, "Gene"], idx[, "Subgroup"], sep = "-")
    result <- data.frame(
        Group_Identifier = identifier, Gene_Group = idx[, "Gene"],
        Sub_Group = idx[, "Subgroup"], Allele = idx[, "Allele"],
        stringsAsFactors = FALSE
    )
    # message(result)
    return(result)
}
#' Unification of Leaders
#'
#' Unifies individual binding regions for forward and reverse primers.
#'
#' @param l.seq.fw Data frame with binding information for forward primers.
#' @param l.seq.rev Data frame with binding information for reverse primers.
#' @param lex.seq Template data frame.
#' @param gap.char The character for indicating alignment gaps.
#' @return Template data frame with annotated binding regions.
#' @keywords internal
unify_leaders <- function(l.seq.fw, l.seq.rev, lex.seq, gap.char) {
    fw.df <- NULL
    rev.df <- NULL
    if (length(l.seq.fw) == 0 && length(l.seq.rev) == 0) {
        return(lex.seq)
    }
    template.df <- lex.seq
    if (length(l.seq.fw) != 0) {
        fw.df <- get_leader_exon_regions_single(l.seq.fw, lex.seq, "fw", gap.char)
        template.df <- add_uniform_leaders_to_seqs(template.df, fw.df)
    }
    if (length(l.seq.rev) != 0) {
        rev.df <- get_leader_exon_regions_single(l.seq.rev, lex.seq, "rev", gap.char)
        template.df <- add_uniform_leaders_to_seqs(template.df, rev.df)
    }
    template.df$Allowed_Start_fw_initial <- template.df$Allowed_Start_fw
    template.df$Allowed_End_fw_initial <- template.df$Allowed_End_fw
    template.df$Allowed_End_rev_initial <- template.df$Allowed_End_rev
    template.df$Allowed_Start_rev_initial <- template.df$Allowed_Start_rev
    template.df$Sequence <- ungap_sequence(template.df$InputSequence, gap.char) # use the ungapped seq from now on only
    return(template.df)
}
#' Assign Binding Regions
#'
#' Augments a template data frame with individual binding regions.
#'
#' @param lex.seqs Data frame with template sequences.
#' @param uni.leaders Data frame with individual allowed binding regions.
#' @return Template data frame with annotated binding regions.
#' @keywords internal
get_leader_exon_regions <- function(lex.seqs, uni.leaders) {
    if (length(uni.leaders) == 0) {
        return(NULL)
    }
    # add missing columns
    if (!"Allowed_Start_fw" %in% colnames(uni.leaders)) {
        uni.leaders$Allowed_Start_fw <- lex.seqs$Allowed_Start_fw
        uni.leaders$Allowed_End_fw <- lex.seqs$Allowed_End_fw
        uni.leaders$Allowed_fw <- ""
        uni.leaders$Allowed_Start_fw_initial <- uni.leaders$Allowed_Start_fw
        uni.leaders$Allowed_End_fw_initial <- uni.leaders$Allowed_End_fw
    }
    if (!"Allowed_Start_rev" %in% colnames(uni.leaders)) {
        uni.leaders$Allowed_Start_rev <- lex.seqs$Allowed_Start_rev
        uni.leaders$Allowed_End_rev <- lex.seqs$Allowed_End_rev
        uni.leaders$Allowed_rev <- ""
        uni.leaders$Allowed_Start_rev_initial <- uni.leaders$Allowed_Start_rev
        uni.leaders$Allowed_End_rev_initial <- uni.leaders$Allowed_End_rev
    }
    # add entries from lex.seqs, where uni.leaders didn't have anything
    fw.idx <- which(uni.leaders$Allowed_fw == "")
    rev.idx <- which(uni.leaders$Allowed_rev == "")
    if (length(fw.idx) != 0) {
        uni.leaders$Allowed_Start_fw[fw.idx] <- lex.seqs$Allowed_Start_fw[fw.idx]
        uni.leaders$Allowed_End_fw[fw.idx] <- lex.seqs$Allowed_End_fw[fw.idx]
        uni.leaders$Allowed_Start_fw_initial[fw.idx] <- lex.seqs$Allowed_Start_fw[fw.idx]
        uni.leaders$Allowed_End_fw_initial[fw.idx] <- lex.seqs$Allowed_End_fw[fw.idx]
    }
    if (length(rev.idx) != 0) {
        uni.leaders$Allowed_Start_rev[rev.idx] <- lex.seqs$Allowed_Start_rev[rev.idx]
        uni.leaders$Allowed_End_rev[rev.idx] <- lex.seqs$Allowed_End_rev[rev.idx]
        uni.leaders$Allowed_Start_rev_initial[rev.idx] <- lex.seqs$Allowed_Start_rev[rev.idx]
        uni.leaders$Allowed_End_rev_initial[rev.idx] <- lex.seqs$Allowed_End_rev[rev.idx]
    }
    # remove duplicate cols
    dup.idx <- which(duplicated(colnames(uni.leaders)))
    if (length(dup.idx) != 0) {
        uni.leaders <- uni.leaders[, -dup.idx]
    }
    return(uni.leaders)
}
#' Individual Binding Annotation
#'
#' Annotate individual binding regions.
#'
#' @param l.seq Data frame with individual binding regions.
#' @param lex.seq Template data frame.
#' @param direction The primer direction for which the binding info is valid.
#' @param gap.char The character for gaps in alignments.
#' @return Template data  frame with annotated binding regions.
#' @keywords internal
get_leader_exon_regions_single <- function(l.seq, lex.seq,
                                           direction = c("fw", "rev"), gap.char) {
    if (length(direction) == 0) {
        stop("Please provide the 'direction' argument.")
    }
    direction <- match.arg(direction)
    # match leader sequences to lex seqs
    # try to match accurately:
    idx <- lapply(lex.seq$Header, function(x) match(x, l.seq$Header)) # hit from seqs to leaders
    any.missing <- any(unlist(lapply(idx, function(x) is.na(x))))
    if (any.missing) {
        # could not match template header to leader headers, try approximate matching
        # NB: substring here is a necessary hack for mapping IMGT leaders to seqs
        idx <- lapply(lex.seq$Header, function(x) grep(substring(x, 1, 30), l.seq$Header, fixed = TRUE))
    }
    # ensure that each template has a unique leader
    hit.len <- vapply(idx, length, integer(1))
    nbr.of.hits <- sum(hit.len)
    if (any(hit.len == 0 | hit.len > 1)) {
        if (any(hit.len == 0)) {
            error.msg <- "Some templates did not have a corresponding binding region. The binding regions of templates for which no allowed region was specified were not changed."
            my.idx <- which(hit.len == 0)
            error.msg <- paste(error.msg, "The IDs of the sequences are:\n", paste(lex.seq$ID[my.idx],
                collapse = "\n", sep = ""
            ))
            my_warning("MissingLeaders", error.msg)
        } else {
            error.msg <- "Some templates had more than one corresponding binding region. Only the first specified binding region was considered in these cases."
            my.idx <- which(hit.len > 1)
            error.msg <- paste(error.msg, "The IDs of the sequences are:\n", paste(lex.seq$ID[my.idx],
                collapse = "\n", sep = ""
            ))
            my_warning("RedundantLeaders", error.msg)
        }
    } else if (nbr.of.hits != nrow(l.seq)) {
        # not all leaders were matched to a template sequence
        used.leaders <- unique(unlist(idx))
        not.used.leaders <- setdiff(seq_len(nrow(l.seq)), used.leaders)
        leader.info <- paste("Leaders with the following headers were not used: ",
            paste(l.seq$Header[not.used.leaders], collapse = ", "),
            sep = ""
        )
        my_warning("Not_all_leaders_matched", "Some allowed regions did not match any template header and were ignored.")
    }
    # select indices that are available if multiple leader regions are given for one
    # sample, take the 1st one arbtirarily
    sel.idx.zero <- which(vapply(idx, length, integer(1)) == 0)
    idx <- sapply(seq_along(idx), function(x) {
        if (x %in% sel.idx.zero) {
            NA
        } else {
            idx[[x]][1]
        }
    })
    sel.idx.lex <- which(!is.na(idx)) # ids of the templates where a leader seq was found
    idx <- unlist(idx)
    if (length(sel.idx.lex) == 0) {
        my_error("Leaders_no_matches", "No matches between templates and allowed binding regions. No binding regions were annotated")
    }
    sel.idx <- idx[sel.idx.lex] # ids of the leader.seqs with a template
    ######
    template.df <- lex.seq[sel.idx.lex, ]
    # the templates' own identifiers, before columns of the leaders are added
    own.identifier <- template.df$Identifier
    idx.add <- which(!(colnames(l.seq) %in% colnames(template.df)))
    leader.col <- paste("Allowed", "_", direction, sep = "")
    template.df[, leader.col] <- l.seq$Allowed[sel.idx] # replace the leader
    # rename the other columns that are already present and add
    cols <- setdiff(colnames(l.seq), leader.col)
    idx.replace <- which(cols %in% colnames(template.df))
    if (length(idx.replace) != 0) {
        template.df[, cols[idx.replace]] <- l.seq[sel.idx, cols[idx.replace]]
    }
    # add the new columns also ..
    if (length(idx.add) != 0) {
        template.df[, colnames(l.seq)[idx.add]] <- l.seq[sel.idx, idx.add]
    }

    # find leader position in sequences with exact matching if we have a forward
    # restriction, select the first match we find, otherwise select the last match we
    # find
    leader.pos <- lapply(seq_len(nrow(template.df)), function(x) {
        gregexpr(
            template.df[x, leader.col],
            template.df$InputSequence[x]
        )
    })
    leader.idx <- NULL
    if (direction == "fw") {
        # always take the first match we find
        leader.idx <- rep(1, length(leader.pos))
    } else {
        # always take the last match we find
        leader.idx <- unlist(lapply(seq_along(leader.pos), function(x) length(unlist(leader.pos[[x]]))))
    }
    leader.s <- sapply(seq_along(leader.pos), function(x) as.numeric(unlist(leader.pos[[x]])[leader.idx[x]]))
    leader.e <- sapply(seq_along(leader.pos), function(x) {
        leader.s[x] + attr(
            leader.pos[[x]][[1]],
            "match.length"
        )[leader.idx[x]] - 1
    })
    # verify that all leader.s and leader.e are defined
    leader.s.ok <- leader.s > 0
    leader.e.ok <- leader.e > 0
    if (any(!leader.s.ok) || any(!leader.e.ok)) {
        warn.msg <- "Some of the input allowed binding sites could not be found in the templates. The affected sequences are:\n"
        idx1 <- which(!leader.s.ok)
        idx2 <- which(!leader.e.ok)
        idx <- union(idx1, idx2)
        warn.msg <- paste(warn.msg, paste(template.df$ID[idx], collapse = "\n", sep = ""))
        my_warning("LeadersNotFound", warn.msg)
    }
    final.df <- retrieve_leader_region(template.df, direction, leader.s, leader.e, gap.char, TRUE) # retrieve leader region: overwrites values of other directions
    final.df <- cbind(final.df, "TemplateIdentifier" = own.identifier)
    if (FALSE) {
        if (any(leader.s.ok)) {
            # set allowed region start/end
            allowed.col.e <- paste("Allowed_End", "_", direction, sep = "")
            allowed.col.s <- paste("Allowed_Start", "_", direction, sep = "")
            template.df[leader.s.ok, allowed.col.s] <- leader.s[leader.s.ok]
            template.df[leader.s.ok, allowed.col.e] <- leader.e[leader.s.ok]
        }
    }
    return(final.df)
}

#' @rdname Output
#' @name Output
#' @aliases write_templates
#' @return \code{write_templates} stores templates to \code{fname}.
#' @export
#' @examples
#'
#' data(Ippolito)
#' # Store templates as FASTA
#' fname.fasta <- tempfile("my_templates", fileext = ".fasta")
#' write_templates(template.df, fname.fasta)
#' # Store templates as CSV
#' fname.csv <- tempfile("my_templates", fileext = ".csv")
#' write_templates(template.df, fname.csv)
write_templates <- function(template.df, fname, ftype = NULL) {
    if (!is(template.df, "Templates")) {
        stop("Please supply a 'Templates' object. ", class_hint(template.df),
            call. = FALSE)
    }
    ftype <- output_format(fname, ftype)
    if (ftype == "FASTA") {
        seqs <- template.df$Sequence
        labels <- template.df$ID
        write_fasta(seqs, as.character(labels), fname)
    } else if (ftype == "CSV") {
        write.csv(template.df, file = fname, row.names = FALSE)
    }
}

#' @rdname Scoring
#' @name Scoring
#' @aliases score_conservation
#' @return A list containing \code{Entropies} and \code{Alignments}.
#' \code{Entropies} is a data frame with conservation scores.
#' Each column indicates a position in the alignment of template sequences
#' and each row gives the entropies of the sequences
#' belonging to a specific group of template sequences.
#' \code{Alignments} is a list of \code{DNABin} objects, where each
#' object gives the alignment corresponding to one group of template sequences.
#' @export
#' @note \code{score_conservation} requires the MAFFT software
#' for multiple alignments (http://mafft.cbrc.jp/alignment/software/).
#' @examples
#' data(Ippolito)
#' if (nzchar(Sys.which("mafft"))) {
#'     entropy.data <- score_conservation(template.df, gap.char = "-", win.len = 18, by.group = TRUE)
#' }
score_conservation <- function(template.df, gap.char = "-",
                               win.len = 30, by.group = TRUE) {
    deprecate_v2(
        "'score_conservation'",
        "Use 'suggest_binding_regions' instead."
    )

    # only align sequences if not aligned already
    require_packages(c("ape", "seqinr"), "scoring the conservation")
    if (!check_tool_function()["MAFFT"]) {
        stop("MAFFT is required for scoring the conservation (http://mafft.cbrc.jp/alignment/software/).")
    }
    if (!any(grepl(gap.char, template.df$InputSequence))) {
        # no gap char found -> sequences are not aligned yet
        message("Aligning sequences ...")
        ali <- align_seqs(template.df$InputSequence, template.df$ID)
    } else {
        message("Assuming that the sequences are pre-aligned.")
        ali <- seqinr::as.alignment(
            nb = length(template.df$InputSequence),
            nam = template.df$ID,
            seq = template.df$InputSequence
        )
    }
    if (is.null(ali)) {
        # alignment wasn't possible
        return(NULL)
    }
    # sanitize the sequences: (carriage returns cause problems in windows)
    ali$seq <- gsub("\r", "", ali$seq)
    bin <- ape::as.DNAbin(ali)
    # create groups in the alignment according to user-anntotation
    # may automatic grouping in the future (clustering?)
    if (by.group) {
        groups <- unique(template.df$Group)
        bins <- lapply(seq_along(groups), function(x) bin[which(template.df$Group == groups[x]), ])
    } else {
        groups <- "default"
        bins <- list(bin)
    }
    # determine conservation according to Shannon entropy for each alignment group
    ali.entropy <- lapply(bins, function(x) shannon_entropy(as.character(x)))
    # create a data frame representation
    entropy.df <- do.call(rbind, ali.entropy)
    rownames(entropy.df) <- groups
    colnames(entropy.df) <- seq_len(ncol(entropy.df))
    names(bins) <- groups
    out <- list("Alignments" = bins, "Entropies" = entropy.df)
    return(out)
}
#' Identification of Gappy Columns in Alignments.
#' @param bins A list of \code{DNABin} alignments.
#' @param gap.cutoff The required percentage of gaps
#' for consideration as a gap column.
#' @param gap.char The gap character in the alignments.
#' @return A list with indices giving the gap columns
#' for every alignment in \code{bins}.
#' @keywords internal
detect_gap_columns <- function(bins, gap.cutoff = 0.95, gap.char = "-") {
    gap.cutoff <- 0.95 # if there is a column 95% gaps, ignore the whole region
    gap.freq <- lapply(bins, function(x) {
        mat <- as.character(x)
        count <- unlist(lapply(seq_len(ncol(mat)), function(y) {
            length(which(mat[, y] == gap.char))
        }))
        freq <- count / nrow(mat)
    })
    # exclude regions with gap percentage above cutoff -> useless to construct primers here
    mask.idx <- lapply(gap.freq, function(x) which(x >= gap.cutoff))
    return(mask.idx)
}
#' @rdname Plots
#' @name Plots
#' @aliases plot_conservation
#' @return \code{plot_conseration} returns a plot showing the degree of sequence conservation in the templates.
#' @export
#' @note Computing the conservation scores for using \code{plot_conservation} requires
#' the MAFFT software for multiple alignments (http://mafft.cbrc.jp/alignment/software/).
#' @examples
#'
#' data(Ippolito)
#' # Select binding regions for every group of templates and plot:
#' template.df <- select_regions_by_conservation(template.df, win.len = 30)
#' if (length(template.df) != 0) {
#'     p1 <- plot_conservation(
#'         attr(template.df, "entropies"),
#'         attr(template.df, "alignments"), template.df
#'     )
#' }
#' # Select binding regions for all templates and plot:
#' data(Ippolito)
#' template.df <- select_regions_by_conservation(template.df, by.group = FALSE)
#' if (length(template.df) != 0) {
#'     p2 <- plot_conservation(
#'         attr(template.df, "entropies"),
#'         attr(template.df, "alignments"), template.df
#'     )
#' }
plot_conservation <- function(entropy.df, alignments, template.df, gap.char = "-") {
    require_packages("ggplot2", "plotting")
    deprecate_v2(
        "'plot_conservation'",
        "Use 'suggest_binding_regions' instead."
    )
    # set gappy columns to 0 conservation for all groups
    gap.idx <- detect_gap_columns(alignments, gap.cutoff = 0.95, gap.char = gap.char)
    m <- match(rownames(entropy.df), names(gap.idx))
    for (i in seq_len(nrow(entropy.df))) { # for each alignment group
        entropy.df[i, gap.idx[[m[i]]]] <- 1 # max entropy
    }
    plot.df <- melt(entropy.df, value.name = "Entropy")
    # since we have [0,1] interval entropies, we can simply convert to conservation:
    colnames(plot.df) <- c("Group", "Position", "Entropy")
    plot.df$Conservation <- 1 - plot.df$Entropy
    # get region data for every group
    get.region.df <- function(allowed.start.fw.old, allowed.end.fw.old,
                              allowed.start.fw.new, allowed.end.fw.new,
                              allowed.start.rev.old, allowed.end.rev.old,
                              allowed.start.rev.new, allowed.end.rev.new) {
        # select unique interval here, but how?
        fw.ori.range <- unique(cbind(
            allowed.start.fw.old,
            allowed.end.fw.old
        ))
        fw.ori.df <- data.frame(
            "Start" = fw.ori.range[, 1],
            "End" = fw.ori.range[, 2],
            "Direction" = "fw",
            "Type" = "Old"
        )
        fw.new.range <- unique(cbind(
            allowed.start.fw.new,
            allowed.end.fw.new
        ))
        fw.new.df <- data.frame(
            "Start" = fw.new.range[, 1],
            "End" = fw.new.range[, 2],
            "Direction" = "fw",
            "Type" = "New"
        )
        rev.ori.range <- unique(cbind(
            allowed.start.rev.old,
            allowed.end.rev.old
        ))
        rev.ori.df <- data.frame(
            "Start" = rev.ori.range[, 1],
            "End" = rev.ori.range[, 2],
            "Direction" = "rev",
            "Type" = "Old"
        )
        rev.new.range <- unique(cbind(
            allowed.start.rev.new,
            allowed.end.rev.new
        ))
        rev.new.df <- data.frame(
            "Start" = rev.new.range[, 1],
            "End" = rev.new.range[, 2],
            "Direction" = "rev",
            "Type" = "New"
        )
        range.df <- rbind(
            fw.ori.df, fw.new.df,
            rev.ori.df, rev.new.df
        )
        return(range.df)
    }
    groups <- names(alignments)
    allowed.df <- vector("list", length(groups))
    for (i in seq_along(alignments)) {
        if (groups[i] == "default") {
            # capture all templates
            sub.df <- template.df
        } else {
            # select individual groups
            sub.df <- template.df[template.df$Group == groups[i], ]
        }
        region.df <- get.region.df(
            sub.df$Allowed_Start_fw_initial_ali,
            sub.df$Allowed_End_fw_initial_ali,
            sub.df$Allowed_Start_fw_ali,
            sub.df$Allowed_End_fw_ali,
            sub.df$Allowed_Start_rev_initial_ali,
            sub.df$Allowed_End_rev_initial_ali,
            sub.df$Allowed_Start_rev_ali,
            sub.df$Allowed_End_rev_ali
        )
        region.df$Group <- groups[i]
        allowed.df[[i]] <- region.df
    }
    allowed.df <- do.call(rbind, allowed.df)
    group.colors <- brewer_colors(8, "Set1")
    group.colors <- colorRampPalette(group.colors)(length(groups))
    group.colors <- c(group.colors, "grey40")
    # only plot the new allowed regions
    allowed.new <- allowed.df[allowed.df$Type == "New", ]
    allowed.old <- allowed.df[allowed.df$Type == "Old", ]
    # get max bar height for any group for a position
    # max.conservation <- ddply(plot.df, c("Position"), summarize, "TotalConservation" = sum(substitute(Conservation)))
    # box.extent <- max(max.conservation$TotalConservation) * 0.1
    box.extent <- max(plot.df$Conservation) * 0.1
    box.ymax <- -0.05 * max(plot.df$Conservation)
    box.ymin <- box.ymax - box.extent
    # select only unique old regions
    allowed.old <- allowed.old[row.names(unique(allowed.old[, c("Start", "End")])), ]
    p <- ggplot2::ggplot() +
        ggplot2::geom_bar(
            data = plot.df, ggplot2::aes(
                x = .data[["Position"]],
                y = .data[["Conservation"]],
                fill = .data[["Conservation"]]
            ),
            stat = "identity",
            position = "stack"
        ) +
        ggplot2::xlab("Position") +
        ggplot2::ylab("Conservation") +
        ggplot2::scale_y_continuous(labels = percent_labels) +
        ggplot2::facet_wrap(~Group, ncol = 2)
    # add rectangles for binding region annotation
    p <- p + ggplot2::geom_rect(
        data = allowed.new,
        ggplot2::aes(
            xmin = .data[["Start"]],
            xmax = .data[["End"]],
            ymax = box.ymax,
            ymin = box.ymin
        ),
        # color = "Type",
        alpha = 1
    ) +
        # don't plot old regions: may not be updated to aligned binding regions
        # geom_rect(data = allowed.old,
        # aes_string(xmin = "Start",
        # xmax = "End",
        # fill = "Type",
        # ymax = box.ymax,
        # ymin = box.ymin),
        # alpha = 0.2) +
        # scale_fill_manual(values = group.colors) +
        ggplot2::scale_fill_gradient()
    ggplot2::ggtitle("Sequence conservation")
    return(p)
}
#' Updates Binding Region in the Alignment by conservation.
#' @param template.df A \code{Templates} object.
#' @param bins A list with \code{DNAbin} alignments, one for each group of template sequences.
#' @param entropy.df A data frame with entropy information.
#' @param gap.char The gap character for alignments.
#' @param win.len The desired length of the new binding region.
#' @param direction The direction for which the binding range shall be adjusted.
#' @return A \code{Templates} object with modified binding regions.
#' @keywords internal
update.binding.ranges.by.conservation <- function(template.df,
                                                  bins,
                                                  entropy.df,
                                                  gap.char = "-",
                                                  win.len = 30, direction = c("fw", "rev")) {
    if (length(direction) == 0) {
        stop("Please provide the 'direction' argument.")
    }
    direction <- match.arg(direction)
    if (direction == "fw") {
        allowed.region <- cbind(
            template.df$Allowed_Start_fw_initial_ali,
            template.df$Allowed_End_fw_initial_ali
        )
    } else {
        allowed.region <- cbind(
            template.df$Allowed_Start_rev_initial_ali,
            template.df$Allowed_End_rev_initial_ali
        )
    }
    step.size <- 1 # shift each window by 5 positions for speedup of computations
    primer.range <- create_primer_ranges(allowed.region[, 2], rep(win.len, nrow(allowed.region)),
        start.position = allowed.region[, 1], step.size = step.size,
        groups = template.df$Group
    )
    primer.ranges <- lapply(
        seq_along(bins),
        function(x) {
            select_primer_region_by_conservation(
                primer.range[primer.range$Group == names(bins)[x], ],
                entropy.df[x, ], 0.1, bins[[x]], gap.char
            )
        } # select top 10% within the allowed region
    )
    # annotate ranges with groups
    for (i in seq_along(primer.ranges)) {
        primer.ranges[[i]] <- cbind(Group = names(bins)[i], primer.ranges[[i]]) # there was an error here ..
    }
    ranges <- do.call(rbind, primer.ranges)
    # select range with smallest entropy for every group
    selected.ranges <- ddply(ranges, "Group", function(x) arrange(x, substitute(Entropy))[1, ])
    # assign new binding regions for every group of template sequences individually
    new.templates <- template.df
    for (i in seq_along(selected.ranges$Group)) {
        group <- selected.ranges$Group[i]
        ali <- as.character(bins[[i]])
        ali.seqs <- unlist(lapply(seq_len(nrow(ali)), function(x) paste0(ali[x, ], collapse = "")))
        # identify templates belonging to this group
        idx <- which(template.df$Group == group)
        sub.df <- template.df[idx, ]
        # set the new aligned sequence
        sub.df$InputSequence <- ali.seqs
        region <- c(selected.ranges[i, "Start"], selected.ranges[i, "End"])
        if (direction == "fw") {
            region.fw <- region
            region.rev <- NULL
        } else {
            region.fw <- NULL
            # convert from absolute posi to relative posi from the end of the seq
            region.rev <- rev(ncol(ali) - region)
        }
        sub.df <- assign_binding_regions(sub.df, region.fw, region.rev)
        # store old (initial binding regions)
        if (direction == "fw") {
            sub.df$Allowed_Start_fw_initial_ali <- template.df[idx, "Allowed_Start_fw_initial_ali"]
            sub.df$Allowed_End_fw_initial_ali <- template.df[idx, "Allowed_End_fw_initial_ali"]
        } else {
            sub.df$Allowed_Start_rev_initial_ali <- template.df[idx, "Allowed_Start_rev_initial_ali"]
            sub.df$Allowed_End_rev_initial_ali <- template.df[idx, "Allowed_End_rev_initial_ali"]
        }
        # overwrite template entry
        new.templates[idx, ] <- sub.df
    }
    return(new.templates)
}

#' @rdname TemplatesFunctions
#' @name TemplatesFunctions
#' @aliases select_regions_by_conservation
#' @return \code{select_regions_by_conservation} returns a
#' \code{Templates} object with adjusted binding regions.
#' The attribute \code{entropies} gives a data frame with positional entropies
#' and the attribute \code{alignments} gives the alignments of the templates.
#' @export
#' @note \code{select_regions_by_conservation} requires the MAFFT software
#' for multiple alignments
#' (http://mafft.cbrc.jp/alignment/software/).
#' @examples
#' data(Ippolito)
#' new.template.df <- select_regions_by_conservation(template.df)
select_regions_by_conservation <- function(template.df,
                                           gap.char = "-",
                                           win.len = 30, by.group = TRUE,
                                           mode.directionality = c("both", "fw", "rev")) {
    deprecate_v2(
        "'select_regions_by_conservation'",
        "Use 'suggest_binding_regions' instead."
    )
    if (!is(template.df, "Templates")) {
        stop("Please input an object of class 'Templates'.")
    }
    if (!check_tool_function()["MAFFT"]) {
        warning("MAFFT is required for selecting conserved regions (http://mafft.cbrc.jp/alignment/software/).")
        return(NULL)
    }
    direction <- match.arg(mode.directionality)
    # note: time could be saved by not computing the entropy of the full sequence, but only the entropy of the possible binding regions?
    # note: individual binding regions are not really respected as selection is via groups and not individual sequences.
    entropy.data <- without_deprecation(
        score_conservation(template.df, gap.char, win.len, by.group)
    )
    if (!by.group) {
        # ignore group annotation for updating binding regions
        template.df$Group <- "default"
    }
    bins <- entropy.data$Alignments # list with DNABin objects
    entropy.df <- entropy.data$Entropies # list with data frames giving the entropies
    if (direction == "fw" || direction == "rev") {
        template.df <- update.binding.ranges.by.conservation(template.df, bins, entropy.df, gap.char, win.len, direction)
    } else if (direction == "both") {
        t.fw <- update.binding.ranges.by.conservation(template.df, bins, entropy.df, gap.char, win.len, "fw")
        template.df <- update.binding.ranges.by.conservation(t.fw, bins, entropy.df, gap.char, win.len, "rev")
    }
    # add additional data (for plotting) as attributes
    attr(template.df, "entropies") <- entropy.df
    attr(template.df, "alignments") <- bins
    return(template.df)
}
