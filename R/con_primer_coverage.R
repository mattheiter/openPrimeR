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
                                settings, updateProgress = NULL,
                                site.columns = FALSE) {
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
    events <- find_binding_events(primers, template.df, settings,
        max.sites = 5e7)
    unknown <- sum(events$status == "binds" & is.na(events$free_energy))
    if (unknown > 0) {
        warning(unknown, " binding events have no free energy: their sites ",
            "have too many ambiguity codes or are longer than 60 bases.")
    }
    # The strings of the sites are only built on request, and for a set with
    # more sites than an evaluation holds (the columns are then its source).
    too_large <- attr(events, "n_sites") > 1e6
    all <- coverage_column_families(events, primers, template.df)
    if (isTRUE(site.columns) || isTRUE(too_large)) {
        return(all)
    }
    all[, c("primer_coverage", "Coverage_Ratio", "mean_annealing_DeltaG")]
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
