#' Conversion between Celsius and Kelvin
#'
#' Converts the input from Kelvin to Celsius or from Celsius to Kelvin.
#'
#' If \code{temp.scale} is 'K', \code{T_m} is transformed from Celsius
#' to Kelvin. If \code{temp.scale} is 'C', \code{T_m} is transformed from
#' Kelvin to Celsius. The default is to transform from Celsius to Kelvin.

#' @param temp The input temperature.
#' @param temp.scale The desired unit of the output temperature.
#'
#' @return Transforms the input temperature to the specified \code{temp.scale}.
#' @keywords internal
convert.temperature <- function(temp, temp.scale = c("K", "C")) {
    # scale: kelvin -> convert to kelvin scale: celsius -> convert to celsius
    if (length(temp.scale) == 0) {
        stop("Please supply the 'temp.scale' parameter.")
    }
    temp.scale <- match.arg(temp.scale)
    if (temp.scale == "K") {
        return(temp + 273.15)
    } else if (temp.scale == "C") {
        return(temp - 273.15)
    } 
}

#' Baldino Formula
#'
#' Computes the melting temperature using the formulation by Baldino.
#'
#' @param sequences Input sequence strings.
#' @param na_salt_conc Sodium ion concentration.
#' @param mg_salt_conc Magensium ion concentration.
#' @param k_salt_conc Potassium ion concentration.
#' @param tris_salt_conc Tris buffer concentration.
#' @param primer_conc Primer concentration.
#'
#' @return The melting temperature for the input sequences.
#' @references 
#' Rychlik, W. J. S. W., W. J. Spencer, and R. E. Rhoads. "Optimization of the annealing temperature for DNA amplification in vitro." Nucleic acids research 18.21 (1990): 6409-6412.
#' @keywords internal
compute.Tm.baldino <- function(sequences, na_salt_conc, mg_salt_conc, k_salt_conc, 
    tris_salt_conc, primer_conc) {
    l <- nchar(sequences)  # assume longest length of the PCR product
    gc.ratio <- compute.gc.ratio(sequences)
    sodium.eq.concentration <- compute.sodium.equivalent.conc(na_salt_conc, mg_salt_conc, 
                                            k_salt_conc, tris_salt_conc)  
    T_mC <- (0.41 * (gc.ratio * 100)) + 
            (16.6 * log10(sodium.eq.concentration*1000)) - (675/l)
    return(T_mC)
}
#' Melting Temperatures of Primers.
#'
#' Computes the melting temperature of every distinct primer sequence once, with
#' the nearest-neighbor model of SantaLucia (1998) and its salt correction, as
#' Primer3 does, on the exact complement of the primer. The primer
#' concentration is the oligonucleotide concentration, so the values are
#' about 6 C above those of MELTING, which version 1 used.
#'
#' For an ambiguous primer, the variant that melts lowest sets
#' \code{lowest}; \code{highest} is the highest one.
#'
#' @param sequences Primer sequences in IUPAC codes, 5' to 3'. Empty strings
#' and \code{NA} give \code{NA}, as do primers with more than 1024 variants.
#' @param pcr The PCR conditions of a \code{DesignSettings} object.
#' @return A data frame with one row per sequence and the columns
#' \code{lowest} and \code{highest} (C), \code{enthalpy} (cal/mol) and
#' \code{entropy} (cal/(mol K)) of the variant with the lowest melting
#' temperature. The energies are \code{NA} beyond 60 bases.
#' @keywords internal
native_melting_temperatures <- function(sequences, pcr) {
    found <- primer_properties(as.character(sequences),
        c("melting_lowest", "melting_highest", "melting_enthalpy",
            "melting_entropy"), pcr)
    names(found) <- c("lowest", "highest", "enthalpy", "entropy")
    found
}
#' Melting Temperatures of the Primers of a Data Frame.
#'
#' @param primer.df Primer data frame.
#' @param primer_conc Primer concentration.
#' @param na_salt_conc Sodium ion concentration.
#' @param mg_salt_conc Magensium ion concentration.
#' @param k_salt_conc Potassium ion concentration.
#' @param tris_salt_conc Tris buffer concentration.
#' @param mode.directionality Direction of primers
#' @param dntp_conc dNTP concentration, in mol/l.
#' @return Data frame with melting temperature info for the input primers:
#' enthalpy, entropy and melting temperature in C and K of the forward and the
#' reverse primers, \code{melting_temp}, the lower of both, and
#' \code{melting_temp_diff}. For ambiguous primers, the variant with the lowest
#' melting temperature counts.
#' @keywords internal
compute.melting.temps <- function(primer.df, primer_conc, na_salt_conc, mg_salt_conc,
    k_salt_conc, tris_salt_conc, mode.directionality = c("fw", "rev", "both"),
    dntp_conc = 8e-4) {

    if (length(mode.directionality) == 0) {
        stop("Please supply the 'mode.directionality' argument.")
    }
    mode.directionality <- match.arg(mode.directionality)
    pcr <- list(primer_concentration = primer_conc, Na_concentration = na_salt_conc,
        Mg_concentration = mg_salt_conc, K_concentration = k_salt_conc,
        Tris_concentration = tris_salt_conc, dNTP_concentration = dntp_conc)
    n <- nrow(primer.df)
    both <- native_melting_temperatures(c(primer.df$Forward, primer.df$Reverse), pcr)
    columns <- function(rows, direction) {
        found <- both[rows, , drop = FALSE]
        out <- data.frame(found$enthalpy, found$entropy, found$lowest,
            convert.temperature(found$lowest, "K"))
        colnames(out) <- paste0(c("DeltaH", "DeltaS", "Tm_C", "Tm_K"), "_", direction)
        out
    }
    Tm.fw <- columns(seq_len(n), "fw")
    Tm.rev <- columns(n + seq_len(n), "rev")
    # the lower of both, NA if there is none
    used.Tm <- pmin(Tm.fw$Tm_C_fw, Tm.rev$Tm_C_rev, na.rm = TRUE)
    temp.diff <- if (n == 0) numeric(0) else
        get.melting.temp.diff(Tm.fw$Tm_C_fw, Tm.rev$Tm_C_rev)
    cbind(Tm.fw, Tm.rev, melting_temp = used.Tm, melting_temp_diff = temp.diff)
}
#' Computation of Maximal Melting Temperature Differences.
#'
#' @param Tm.fw The melting temperatures of forward primers.
#' @param Tmr.rev The melting temperatures of reverse primers.
#' @return The worst-case melting temperature difference, for every primer.
#' @keywords internal
get.melting.temp.diff <- function(Tm.fw, Tm.rev) {
    if (length(Tm.fw) != 0) {
        fw.idx <- which(!is.na(Tm.fw))
    } else {
        fw.idx <- NULL
    }
    if (length(Tm.rev) != 0) {
        rev.idx <- which(!is.na(Tm.rev))
    } else {
        rev.idx <- NULL
    }
    max.len <- max(length(Tm.fw), length(Tm.rev))
    temp.diff.fw <- rep(0, max.len)
    temp.diff.rev <- rep(0, max.len)
    if (length(fw.idx) != 0) {
        temp.diff.fw[fw.idx] <- sapply(fw.idx, function(x) max(c(abs(Tm.fw[x] - Tm.fw), abs(Tm.fw[x] - Tm.rev)), na.rm = TRUE))
    }
    if (length(rev.idx) != 0) {
        temp.diff.rev[rev.idx] <- sapply(rev.idx, function(x) max(c(abs(Tm.rev[x] - Tm.rev), abs(Tm.rev[x] - Tm.fw)), na.rm = TRUE))
    }
    temp.diff <- sapply(seq_along(temp.diff.fw), function(x) max(c(temp.diff.fw[x], temp.diff.rev[x])))
    return(temp.diff)
}
#' Sodium-equivalent Concentration
#'
#' Computes the sodium-equivalent concentration for the input ion concentrations.
#'
#' @param na_salt_conc Sodium ion concentration.
#' @param mg_salt_conc Magensium ion concentration.
#' @param k_salt_conc Potassium ion concentration.
#' @param tris_salt_conc Tris buffer concentration.
#' @return The sodium-equivalent concentration of the input ion concentrations.
#' @references
#' Record, M. Thomas. "Effects of Na+ and Mg++ ions on the helix–coil transition of DNA." 
#' Biopolymers 14.10 (1975): 2137-2158.
#'
#' Owczarzy, Richard, et al. "Predicting stability of DNA duplexes in solutions containing magnesium and monovalent cations." 
#' Biochemistry 47.19 (2008): 5336-5353.
#'
#' Peyret, Nicolas. Prediction of nucleic acid hybridization: parameters and algorithms. 
#' Detroit: Wayne State University, 2000.
#' @keywords internal
compute.sodium.equivalent.conc <- function(na_salt_conc, mg_salt_conc, k_salt_conc, 
    tris_salt_conc) {
    # beta: correction factor from Peyret (2000)
    beta <- 3.3
    na_salt_eq <- beta * sqrt(mg_salt_conc) + na_salt_conc + k_salt_conc + tris_salt_conc / 2 # sodium equivalent concentration
    return(na_salt_eq)
}

