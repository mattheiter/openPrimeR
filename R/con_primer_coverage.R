#########
# Primer coverage functions
#########

#' Unique Coverage Indices
#"
#' Computes the indices of templates that are covered uniquely 
#' covered by an individual primer.
#'
#' @param primer.df Primer data frame.
#' @param template.df Template data frame.
#'
#' @return Index of templates uniquely covered per input primer.
#' @keywords internal
compute.unique.covered.idx <- function(primer.df, template.df) {
    # computes the unique coverage of a primer (the number of templates that are not
    # covered by the other primers in the set)
    cvd.idx <- covered_indices(primer.df, template.df)
    unique.idx <- lapply(seq_along(cvd.idx), function(x) setdiff(cvd.idx[[x]], intersect(cvd.idx[[x]], 
        unlist(cvd.idx[-x]))))
    return(unique.idx)
}

#' Conversion of Coverage Strings to Indices.
#'
#' Converts the input coverage strings (comma separated template Identifiers) into indices.
#'
#' @param covered.seqs Strings of covered sequences to be converted.
#' @param template.df Template data frame containing the identifiers of templates
#'
#' @return Indices of covered templates.
#' @keywords internal
covered.seqs.to.idx <- function(covered.seqs, template.df) {
    #print("covered.seqs.to.idx")
    #print(covered.seqs)
    idx <- lapply(strsplit(as.character(covered.seqs), split = ","), 
        function(x) {
            if (all(is.na(x))) {
                NULL
            } else {
                match(as.numeric(x), template.df$Identifier)
            }
    })
    return(idx)
}
#' Covered Templates
#'
#' Get the indices of covered templates.
#'
#' @param Tm.set Primer data frame.
#' @param template.df Template data set.
#'
#' @return Index of templates that are covered by the primers in \code{Tm.set}.
#' @keywords internal
get.covered.templates <- function(Tm.set, template.df) {
    # for each template, return the idx of covering primers Tm.set: primer data frame
    # template.df: template data frame
    covered <- covered_indices(Tm.set, template.df)
    # invert once: (primer, template) pairs grouped by template
    primer <- rep.int(seq_along(covered), lengths(covered))
    template <- unlist(covered, use.names = FALSE)
    keep <- !is.na(template)
    by.template <- factor(template[keep], levels = seq_along(template.df$Identifier))
    template.coverage <- split(primer[keep], by.template)
    names(template.coverage) <- NULL
    return(template.coverage)
}
#' 3' Mismatch Check.
#'
#' Check for mismatches at primer 3' ends.
#'
#' @param template.df Template data frame.
#' @param primer.df Primer data frame.
#' @param mode.directionality Primer directionality.
#' @return Returns the distance of mismatches from the 3' terminal end of primers. 
#' @keywords internal
check.3prime.mismatches <- function(template.df, primer.df, 
                           mode.directionality = c("fw", "rev", "both")) {
     if (length(mode.directionality) == 0) {
        stop("Please supply the 'mode.directionality' argument.")
    }
    mode.directionality <- match.arg(mode.directionality)
    fw.idx <- primer.df$Forward != ""
    rev.idx <- primer.df$Reverse != ""
    if (mode.directionality == "fw") {
        mismatches <- get.3prime.mismatch.pos(primer.df$Forward, primer.df$Mismatch_pos_fw)
    } else if (mode.directionality == "rev") {
        mismatches <- get.3prime.mismatch.pos(primer.df$Reverse, primer.df$Mismatch_pos_rev)
    } else {
        fw.mismatches <- get.3prime.mismatch.pos(primer.df$Forward, primer.df$Mismatch_pos_fw)
        rev.mismatches <- get.3prime.mismatch.pos(primer.df$Reverse, primer.df$Mismatch_pos_rev)
        mismatches <- vector("list", length(fw.mismatches))
        for (x in seq_along(fw.mismatches)) {
            if (fw.idx[x] && rev.idx[x]) {
                res <- sapply(seq_along(fw.mismatches[[x]]), function(y) min(c(fw.mismatches[[x]][[y]], 
                  rev.mismatches[[x]][[y]])))
            } else if (fw.idx[x]) {
                res <- fw.mismatches[[x]]
            } else {
                res <- rev.mismatches[[x]]
            }
            mismatches[[x]] <- res
        }
    }
    return(mismatches)
}
#' 3' Hexamer Check.
#'
#' Check whether the 3' hexamer of a primer is fully complementary
#' to the corresponding region in the template.
#'
#' @param template.df Template data frame.
#' @param primer.df Primer data frame.
#' @param mode.directionality Primer directionality.
#' @return Returns \code{TRUE} if the 3' hexamer of a primer is fully complementary
#' to the corresponding template region and \code{FALSE} otherwise.
#' @keywords internal
check.3prime.hexamers <- function(template.df, primer.df, 
                           mode.directionality = c("fw", "rev", "both")) {
    term.pos <- check.3prime.mismatches(template.df, primer.df, 
                           mode.directionality = mode.directionality)
    hexamer.ok <- lapply(term.pos, function(x) x > 6) # TRUE, if hexamer is free of mismatches
    return(hexamer.ok)
}

#' Identification of 3' Mismatches.
#'
#' Computes the lastmost position of a 3' mismatches of a primer with a template.
#'
#' @param primers Primer sequence strings.
#' @param mismatches Comma-separated strings containing the primer mismatch positions.
#'
#' @return The closest position of a mismatch relative to the 3' end of the primer.
#' Here, 1 indicates the terminal position, 2 the penultimate position, and so on.
#' No mismatch is indicated by an infinite value.
#' @keywords internal
get.3prime.mismatch.pos <- function(primers, mismatches) {
    # mismatches: mismatches string vector from primer.df primers: primer character
    # vector
    mm <- mismatch.string.to.list(mismatches)
    # no mismatch -> position is Inf (needed for filtering)
    res <- lapply(seq_along(mm), function(x) 
        if (length(mm[[x]]) != 0) {
            # select primers with mismatches:
            idx <- which(sapply(mm[[x]], function(y) !is.na(y[1])))
            r <- rep(Inf, length(mm[[x]]))
            r[idx] <- sapply(mm[[x]][idx], function(y) nchar(primers[x]) - max(y) +1 ) # worst-case position (furthest mismatch 3' prime)
            r
        } 
    ) 
    return(res)
}
#' Identification of Mismatch Mutations.
#'
#' Identifies primers that induce mutations due to mismatch binding.
#'
#' Checks for one primer and all covered templates whether any templates are bound
#' with mismatches such that a forbidden mutation is induced. A boolean vector indicating 
#' which binding events induce a forbidden mutation is returned.
#'
#' @param primer.seq Primer sequence string.
#' @param pos.start Binding position of primer (start).
#' @param pos.end Binding position of primer (end).
#' @param template.df Template data frame.
#' @param covered.seqs Identifiers of covered templates.
#' @param ORF.data Reading frame information of templates.
#' @param mode.directionality Directionality of primers.
#' @param mutation.types Character vector of the mutation types to be checked for.
#' @return TRUE if the \code{primer.seq} induces a mutation that is
#' forbidden according to the provided \code{mutation.types}.
#' @keywords internal
check.mutations <- function(primer.seq, pos.start, pos.end, template.df, covered.seqs, 
                            ORF.data, mode.directionality = c("fw", "rev"),
                            mutation.types = c("stop_codon", "substitution")) {

    if (length(mode.directionality) == 0) {
        stop("Please supply the 'mode.directionality' argument.")
    }
    if (length(mutation.types) == 0) {
        return(NULL)
    }
    mutation.types <- match.arg(mutation.types, several.ok = TRUE)
    mode.directionality <- match.arg(mode.directionality)
    if (primer.seq == "") {
        return(NULL)
    }
    template.idx <- match(covered.seqs, template.df$Identifier)
    if (length(template.idx) == 0) {
        # nothing to check
        return(NULL)  # no stop codons found
    }
    ORFs <- ORF.data$Frame
    cur.ORF <- ORFs[template.idx]
    my.lex <- template.df[template.idx, ]
    seqs.exon.nt <- my.lex$Sequence
    primer.seqs.nt <- seqs.exon.nt
    # incorporate the changes from the primer seqs into the sequences
    if (mode.directionality == "fw") {
        substr(primer.seqs.nt, pos.start, pos.end) <- primer.seq
    } else {
        substr(primer.seqs.nt, pos.start, pos.end) <- rev.comp.sequence(primer.seq)
    }
    S <- strsplit(seqs.exon.nt, split = "")
    P <- strsplit(primer.seqs.nt, split = "")
    result <- data.frame(matrix(rep(FALSE, length(template.idx) * length(mutation.types)), 
                        nrow = length(template.idx), ncol = length(mutation.types)))
    colnames(result) <- mutation.types
    for (k in seq_along(S)) {
        frame <- cur.ORF[[k]]
        # compare translated amplicon (primer mismatches) and nt seqs
        seq.aa <- paste(translate_dna(S[[k]], frame), collapse = "")
        primer.aa <- paste(translate_dna(P[[k]], frame), collapse = "")
        highlight.aa <- highlight.mismatch(tolower(seq.aa), tolower(primer.aa))
        types <- highlight.aa$type
        #print(seq.aa)
        #print(primer.aa)
        #print(unlist(types))
        idx <- which(sapply(types, function(x) mutation.types %in% x)) 
        result[k, idx] <- TRUE # disallowed mutation type found
    }
    return(result)
}

#' Evaluation of Coverage.
#'
#' Re-evaluates the coverage of primers under exclusion of certain templates.
#'
#' This function requires that \code{primers} was already annotated with primer coverage before.
#'
#' @param primers Primer data frame.
#' @param excluded.seqs Identifiers of templates to be excluded.
#' @param template.df Template data frame
#' @return Primer data frame with updated coverage under the exclusion of \code{excluded.seeqs}.
#' @keywords internal
evaluate.diff.primer.cvg <- function(primers, excluded.seqs, template.df) {
    if (!"primer_coverage" %in% colnames(primers)) {
        stop("Differential primer cvg can only be used when cvg has already been computed!")
    }
    if (length(excluded.seqs) == 0) {
        return(primers)  # nothing to adjust
    }
    # need to update the string with covered seqs in the primer data frame
    s <- strsplit(primers$Covered_Seqs, split = ",")
    updated.seqs <- do.call(rbind, lapply(seq_along(s), function(i) {
        seqs <- as.numeric(s[[i]])
        m <- match(seqs, excluded.seqs)
        rm.idx <- which(!is.na(m))
        if (length(rm.idx) != 0) {
            seqs <- seqs[-rm.idx]
        }
        # turn vectors into strings again
        cvg.count <- length(seqs)
        seqs <- paste(seqs, collapse = ",", sep = "")
        data.frame(Covered_Seqs = seqs, primer_coverage = cvg.count, Coverage_Ratio = cvg.count/nrow(template.df), 
            stringsAsFactors = FALSE)
    }))
    # update the input data frame
    primers[, colnames(updated.seqs)] <- updated.seqs
    # order again by cvg count
    primers <- primers[order(primers$primer_coverage, decreasing = TRUE), ]
    return(primers)
}

#' Evaluation of Primer Coverage.
#'
#' Evaluates the coverage of a set of primers.
#'
#' @param template.df Template data frame.
#' @param primers Primer data frame.
#' @param mode.directionality Primer directionality.
#' @param allowed.mismatches The number of allowed mismatches per binding event.
#' @param allowed.region.definition Definition of the target binding sites used for evaluating the coverage.
#' If \code{allowed.region.definition} is \code{within}, primers have to lie within the allowed binding region.
#' If \code{allowed.region.definition} is \code{any}, primers have to overlap with the allowed binding region.
#' The default is that primers have to bind within the target binding region.
#' @param amino.acid.rule Whether a binding event with mismatches in an
#' expressed region has to keep the amino acids (the \code{amino_acid_rule} option).
#' @param updateProgress Progress callback function for shiny.
#' @return Primer data frame with information on the covered template sequences.
#' @keywords internal
evaluate.basic.cvg <- function(template.df, primers, mode.directionality = c("fw", "rev", "both"), 
                               allowed.mismatches,
                               allowed.region.definition = c("within", "any"), updateProgress = NULL,
                               amino.acid.rule = TRUE) {

    if (length(mode.directionality) == 0) {
        stop("Please supply the 'mode.directionality' argument.")
    }
    if (length(allowed.region.definition) == 0) {
        stop("Please supply the 'allowed.region.definition' argument.")
    }
    mode.directionality <- match.arg(mode.directionality)
    allowed.region.definition <- match.arg(allowed.region.definition)
    if (length(template.df) == 0 || nrow(template.df) == 0 || length(primers) == 0  || nrow(primers) == 0) {
        return(NULL)
    }
    #message("computing cvg for: ", nrow(primers), " primers.")
    if (amino.acid.rule && allowed.mismatches > 0) {
        directions <- mode.directionality
        if (directions == "both") {
            directions <- c("fw", "rev")
        }
        warn_unknown_frames(template.df, directions)
    }
    sites <- lapply(c(fw = "fw", rev = "rev"), function(direction) {
        # a direction that was not asked for binds nowhere
        searched <- primers
        if (!mode.directionality %in% c(direction, "both")) {
            searched <- primers[0, ]
        }
        direction_binding_sites(searched, template.df, direction,
            allowed.mismatches, allowed.region.definition, amino.acid.rule)
    })
    details <- lapply(c(on = "on_target", off = "off_target"), function(mode) {
        selected <- lapply(c(fw = "fw", rev = "rev"), function(direction) {
            select_sites(sites[[direction]], direction, mode)
        })
        basic_coverage_columns(selected$fw, selected$rev, primers, template.df)
    })
    colnames(details$off) <- paste0("Off_", colnames(details$off))
    cvg.df <- cbind(details$on, details$off)
    return(cvg.df)
}

#' Evaluation of Primer Coverage.
#'
#' Evaluates the coverage of a set of primers.
#'
#' @param template.df Template data frame.
#' @param primers Primer data frame.
#' @param mode.directionality Primer directionality.
#' @param settings A \code{DesignSettings} object.
#' @param updateProgress Progress callback function for shiny.
#' @return Primer data frame with information on the covered template sequences.
#' @keywords internal
evaluate.primer.cvg <- function(template.df, primers, mode.directionality = c("fw", "rev", "both"), 
                                settings, updateProgress = NULL) {
    mode.directionality <- match.arg(mode.directionality)
    if (length(template.df) == 0 || nrow(template.df) == 0 ||
        length(primers) == 0 || nrow(primers) == 0) {
        return(NULL)
    }
    rules <- coverage_rules(settings)
    if (rules$amino.acid.rule && rules$allowed.mismatches > 0) {
        directions <- mode.directionality
        if (directions == "both") {
            directions <- c("fw", "rev")
        }
        warn_unknown_frames(template.df, directions)
    }
    message("Computing constrained coverage ...")
    # one search of the binding sites: the columns follow from the events
    events <- find_binding_events(primers, template.df, settings)
    columns <- function(mode, prefix) {
        out <- event_coverage_columns(events, primers, template.df, mode)
        colnames(out) <- paste0(prefix, colnames(out))
        out
    }
    basic <- columns("basic", "Basic_")
    basic.off <- columns("off_target", "Basic_Off_")
    on <- columns("on_target", "")
    off <- columns("off_target", "Off_")
    cbind(basic, basic.off, on, off,
        event_value_columns(events, primers, template.df))
}
#' Determination of the Free Binding Energy.
#'
#' Computes the free energy of annealing between primers and the templates they
#' cover. If the \code{mode} is set to "on_target", the binding events in the
#' allowed region are taken, if it is set to "off_target", the off-target
#' events.
#'
#' The energy is that of the primer and the strand it anneals to at the site. Of
#' a primer pair, the lower of the two energies is reported for each template.
#' Where a sequence has IUPAC codes, the strongest of its variants counts.
#'
#' @param primer.df A \code{Primers} object.
#' @param template.df A \code{Templates} object.
#' @param settings A \code{DesignSettings} object.
#' @param mode Whether on-target or off-target events are taken.
#' @param energy A function of the rows of the primers, their sequences and the
#' templates as the primers read them, returning one free energy in kcal/mol
#' each, or \code{NULL} for \code{\link{native_duplex_energies}} at 37 C.
#'
#' @return A list with the free energies of the events of every primer, in the
#' order of its covered templates; \code{NULL} for a primer without events.
#' @keywords internal
get.duplex.energies <- function(primer.df, template.df, settings,
    mode = c("on_target", "off_target"), energy = NULL) {
    if (length(mode) == 0) {
        stop("Please provide the 'mode' argument.")
    }
    mode <- match.arg(mode)
    if (is.null(energy)) {
        energy <- function(rows, primers, sites) {
            native_duplex_energies(primers, sites, PCR(settings))
        }
    }
    prefix <- if (mode == "on_target") "" else "Off_"
    covered <- covered.seqs.to.idx(primer.df[[paste0(prefix, "Covered_Seqs")]],
        template.df)
    positions <- function(name) {
        lapply(strsplit(as.character(primer.df[[paste0(prefix, name)]]), ","),
            as.integer)
    }
    templates <- as.character(template.df$Sequence)
    # the sites of one direction, with the primer and the event they belong to
    events <- function(direction) {
        sequence <- if (direction == "fw") "Forward" else "Reverse"
        start <- positions(paste0("Binding_Position_Start_", direction))
        end <- positions(paste0("Binding_Position_End_", direction))
        used <- which(primer.df$Direction %in% c(direction, "both") &
            lengths(covered) > 0)
        count <- lengths(covered)[used]
        found <- data.frame(row = rep(used, count), event = sequence(count))
        site <- substring(templates[unlist(covered[used])],
            unlist(start[used]), unlist(end[used]))
        if (direction == "rev" && length(site) > 0) {
            site <- as.character(Biostrings::reverseComplement(
                Biostrings::DNAStringSet(site)))
        }
        found$primer <- as.character(primer.df[[sequence]])[found$row]
        found$site <- as.character(site)
        found$energy <- if (nrow(found) > 0) {
            energy(found$row, found$primer, found$site)
        } else {
            numeric(0)
        }
        found
    }
    found <- rbind(events("fw"), events("rev"))
    out <- vector("list", nrow(primer.df))
    for (i in unique(found$row)) {
        own <- found[found$row == i, , drop = FALSE]
        # of a pair, the two events of a template have the same number
        out[[i]] <- as.vector(tapply(own$energy, own$event, min))
    }
    unknown <- sum(is.na(found$energy))
    if (unknown > 0) {
        warning(unknown, " binding events have no free energy: their sites ",
            "have too many ambiguity codes or are longer than 60 bases.")
    }
    out
}
#' Free Binding Energies of Primers on Sites
#'
#' Computes duplex free energies with the thermodynamics code of Primer3.
#'
#' @param primers Primer sequences, 5' to 3'.
#' @param sites For each primer, the template as the primer reads it, 5' to 3',
#' with as many bases as the primer.
#' @param pcr The PCR conditions, as of \code{PCR(settings)}.
#' @param temperature The temperature of the free energy in degrees Celsius.
#'
#' @return The free energies in kcal/mol, \code{NA} where there is none.
#' @keywords internal
native_duplex_energies <- function(primers, sites, pcr, temperature = 37) {
    rcpp_binding_energies(as.character(primers), as.character(sites),
        pcr_concentrations(pcr), temperature + 273.15, core_threads())
}
#' Concentrations of the PCR Conditions
#'
#' @param pcr The PCR conditions of a \code{DesignSettings} object.
#'
#' @return Sodium, magnesium, potassium, Tris, dNTPs, primer and template in
#' mol/l, as the core takes them; 0 for what is not given, except dNTPs, which
#' are 0.8 mM then, as in the default settings.
#' @keywords internal
pcr_concentrations <- function(pcr) {
    concentration <- function(name, missing = 0) {
        value <- pcr[[name]]
        if (length(value) == 0) missing else as.numeric(value)
    }
    concentrations <- c(vapply(c("Na_concentration", "Mg_concentration",
        "K_concentration", "Tris_concentration"), concentration, numeric(1)),
        dNTP_concentration = concentration("dNTP_concentration", 8e-4),
        vapply(c("primer_concentration", "template_concentration"),
            concentration, numeric(1)))
    unname(concentrations)
}
#' Identification of Mutations Induced by Mismatch Binding Events.
#'
#' Identifies whether mutations are induced by mismatch binding events.
#'
#' Checks for one primer and all covered templates whether any templates are bound
#' with mismatches such that mismatches are induced. A numeric vector indicating 
#' which binding events induce a forbidden mismatch according to 
#' \code{mutation.types} is returned such that \code{1} indicates forbidden events
#' and \code{0} allowed events.
#'
#' @param primer.df A \code{Primers} object.
#' @param template.df A \code{Template} object.
#' @param mutation.types Character vector of the mutation types to be checked for.
#' @return A list containing data frames where an entry of 1 is present if the \code{primer.seq} induces a mutation that is
#' forbidden according to the provided \code{mutation.types}, otherwise 0.
#' @keywords internal
mismatch.mutation.check <- function(primer.df, template.df, mutation.types = c("stop_codon", "substitution")) {
    mutation.types <- match.arg(mutation.types, several.ok = TRUE) 
    all.covered.seqs <- strsplit(primer.df$Covered_Seqs, split = ",")
    ORF.data <- get.ORFs(template.df)
    primer.starts.fw <- lapply(strsplit(primer.df$Binding_Position_Start_fw, split = ","), as.numeric)
    primer.ends.fw <- lapply(strsplit(primer.df$Binding_Position_End_fw, split = ","), as.numeric)
    primer.starts.rev <- lapply(strsplit(primer.df$Binding_Position_Start_rev, split = ","), as.numeric)
    primer.ends.rev <- lapply(strsplit(primer.df$Binding_Position_End_rev, split = ","), as.numeric)
    x <- NULL
    #for (x in seq_i
    stop.list <- unlist(lapply(seq_len(nrow(primer.df)), function(x) {
        covered.seqs <- all.covered.seqs[[x]]
        stop.check.fw <- check.mutations(primer.df$Forward[x], primer.starts.fw[[x]], primer.ends.fw[[x]],
                                           template.df, covered.seqs, ORF.data, "fw", mutation.types)
        stop.check.rev <- check.mutations(primer.df$Reverse[x], primer.starts.rev[[x]], primer.ends.rev[[x]], 
                                            template.df, covered.seqs, ORF.data, "rev", mutation.types)
        primer.type <- primer.df$Direction[x]
        if (primer.type == "both") {
            # any stop codon in a pair -> exclusion
            if (length(stop.check.fw) != 0 && length(stop.check.rev) != 0) {
                stop.check <- stop.check.fw | stop.check.rev
            } else {
                stop.check <- NULL
           }
        } else if (primer.type == "fw") {
            stop.check <- stop.check.fw
        } else if (primer.type == "rev") {
            stop.check <- stop.check.rev
        }
        # output 1 for stop codon and 0 for no stop codon
        stop.check <- 1 * stop.check # numeric
        list(stop.check)
    }), recursive = FALSE)
    return(stop.list)
}
