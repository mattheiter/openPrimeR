#######
# Secondary structures of primers
########

#' Hairpins of Primers.
#'
#' Computes the free energy of the most stable hairpin of every primer with
#' Primer3's thal and its DNA parameters, for every distinct primer and
#' temperature once. For an ambiguous primer, the most stable of its variants
#' counts.
#'
#' @param sequences Primer sequences in IUPAC codes, 5' to 3'. Empty strings
#' and \code{NA} give \code{NA}, as do primers with more than 60 bases or
#' more than 1024 variants.
#' @param temperature The temperature in degrees Celsius, for every primer or
#' one for all.
#' @param pcr The PCR conditions of a \code{DesignSettings} object. Missing
#' salts are the defaults of the core.
#' @param structures Whether to return the structures.
#' @return A data frame with the free energy in kcal/mol, 0 for a primer
#' without a hairpin, and, if \code{structures}, the structure in dot-bracket
#' notation: brackets for paired bases and dots for the others.
#' @keywords internal
native_hairpins <- function(sequences, temperature, pcr = NULL,
    structures = FALSE) {
    sequences <- as.character(sequences)
    sequences[is.na(sequences)] <- ""
    temperature <- rep_len(as.numeric(temperature), length(sequences))
    if (is.null(pcr)) {
        pcr <- list(K_concentration = 0.05, Mg_concentration = 0.0015,
            primer_concentration = 2e-7)
    }
    found <- rcpp_primer_hairpins(sequences, temperature + 273.15,
        pcr_concentrations(pcr), structures, core_threads())
    colnames(found) <- c("deltaG", "Structure")
    found
}
#' Secondary Structure Computations.
#'
#' Computes the hairpins of the input primers with Primer3's thal.
#'
#' The free energy is that of the most stable hairpin at the annealing
#' temperature, in kcal/mol; 0 if the primer does not fold. Version 1 used
#' ViennaRNA, whose RNA parameters give energies about 2 kcal/mol
#' lower (more stable) than DNA parameters do at 37 degrees Celsius.
#' 
#' @param primer.df Primer data frame.
#' @param mode.directionality Direction of primers.
#' @param annealing.temperature Temperatures at which to compute secondary
#' structures, one or one for every primer.
#' @param pcr The PCR conditions of a \code{DesignSettings} object, or
#' \code{NULL}.
#' @param structures Whether to report the structures. Otherwise they are
#' \code{NA}.
#' @return Data frame with secondary structure information.
#' @keywords internal
compute_secondary_structures <- function(primer.df, mode.directionality = c("fw", "rev", "both"),
    annealing.temperature, pcr = NULL, structures = FALSE) {
    if (!is(primer.df, "Primers")) {
        stop("Please supply a valid set of primers.")
    }
    if (length(annealing.temperature) == 0) {
        stop("Please supply an annealing temperature.")
    }
    if (length(mode.directionality) == 0) {
        stop("Please supply the 'mode.directionality' argument.")
    }
    mode.directionality <- match.arg(mode.directionality)
    n <- nrow(primer.df)
    annealing.temperature <- rep_len(as.numeric(annealing.temperature), n)
    fw.idx <- which(primer.df$Forward != "")
    rev.idx <- which(primer.df$Reverse != "")
    str.fw <- native_hairpins(primer.df$Forward[fw.idx],
        annealing.temperature[fw.idx], pcr, structures)
    str.rev <- native_hairpins(primer.df$Reverse[rev.idx],
        annealing.temperature[rev.idx], pcr, structures)
    out <- data.frame(Structure_fw = rep(NA_character_, n),
        Structure_rev = rep(NA_character_, n),
        Structure_deltaG_fw = rep(0, n), Structure_deltaG_rev = rep(0, n),
        stringsAsFactors = FALSE)
    if (mode.directionality == "both") {
        # NA for the direction a primer does not have
        out$Structure_deltaG_fw <- out$Structure_deltaG_rev <- NA_real_
        out$Structure_deltaG_fw[fw.idx] <- str.fw$deltaG
        out$Structure_deltaG_rev[rev.idx] <- str.rev$deltaG
        out$Structure_fw[fw.idx] <- str.fw$Structure
        out$Structure_rev[rev.idx] <- str.rev$Structure
    } else if (mode.directionality == "fw") {
        out$Structure_fw[fw.idx] <- str.fw$Structure
        out$Structure_deltaG_fw[fw.idx] <- str.fw$deltaG
    } else {
        out$Structure_rev[rev.idx] <- str.rev$Structure
        out$Structure_deltaG_rev[rev.idx] <- str.rev$deltaG
    }
    if (n > 0) {
        both <- cbind(out$Structure_deltaG_fw, out$Structure_deltaG_rev)
        out$Structure_deltaG <- ifelse(rowSums(!is.na(both)) == 0, NA_real_,
            do.call(pmin, c(as.data.frame(both), na.rm = TRUE)))
    }
    return(out)
}
