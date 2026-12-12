########
# Constraint: cross dimerization
########

#' PCR Conditions for the Native Computations.
#'
#' @param primer_conc Primer concentration.
#' @param na_salt_conc Sodium ion concentration.
#' @param mg_salt_conc Magensium ion concentration.
#' @param k_salt_conc Potassium ion concentration.
#' @param tris_salt_conc Tris buffer concentration.
#' @param dntp_conc dNTP concentration, in mol/l.
#' @return A list in the form of the PCR conditions of a
#' \code{DesignSettings} object.
#' @keywords internal
pcr_list <- function(primer_conc, na_salt_conc, mg_salt_conc, k_salt_conc,
    tris_salt_conc, dntp_conc = 8e-4) {
    list(primer_concentration = primer_conc, Na_concentration = na_salt_conc,
        Mg_concentration = mg_salt_conc, K_concentration = k_salt_conc,
        Tris_concentration = tris_salt_conc, dNTP_concentration = dntp_conc)
}
#' Free Energies of Dimers.
#'
#' Computes the free energy of the most stable dimer of every pair of primers
#' with Primer3's thal, at 37 degrees Celsius, as the stated cutoffs are. Of
#' ambiguous primers, the most stable pair of variants counts. Every distinct
#' pair is computed once, whatever its order.
#'
#' @param s1 Primer sequences, 5' to 3'.
#' @param s2 The partners of \code{s1}, 5' to 3'.
#' @param pcr The PCR conditions of a \code{DesignSettings} object.
#' @param no.structures Whether the structures are left out.
#' @return A data frame with the free energy in kcal/mol (0 if nothing pairs),
#' the structure as text in three lines (empty without structures), and
#' the indices of both primers in \code{s1} and \code{s2}. A pair without
#' value (a primer of more than 60 bases, or too many variants) is \code{NA}
#' and gives a warning.
#' @keywords internal
native_dimer_data <- function(s1, s2, pcr, no.structures = FALSE) {
    s1 <- as.character(s1)
    s2 <- as.character(s2)
    if (length(s1) != length(s2)) {
        stop("Cannot compute dimerization: s1 and s2 have different lengths.")
    }
    found <- rcpp_dimer_energies(s1, s2, pcr_concentrations(pcr), 310.15,
        !no.structures, core_threads())
    if (anyNA(found$free_energy)) {
        warning(sum(is.na(found$free_energy)), " dimers could not be ",
            "computed: a primer has more than 60 bases or the variants of ",
            "a pair are too many.", call. = FALSE)
    }
    structure <- found$structure
    # as complete rows are kept when values are missing
    structure[is.na(structure) & !is.na(found$free_energy)] <- ""
    data.frame(DeltaG = found$free_energy, Structure = structure,
        Idx1 = seq_along(s1), Idx2 = seq_along(s2), stringsAsFactors = FALSE)
}

#' Self dimerization
#' 
#' Computes possible self-dimers.
#'
#' @param primers.1 Input primers
#' @param primers.2 (Copy/reverse) of the input primers 
#' @param pcr The PCR conditions as a list, see \code{\link{pcr_list}}.
#' @param annealing.temp Not used: dimers are computed at 37 degrees Celsius.
#' @param no.structures Whether the dimerization structure shall be computed.
#' @return Possible self-dimer conformations.
#' @keywords internal
get_self_dimers <- function(primers.1, primers.2, pcr, annealing.temp = NULL,
                            no.structures = FALSE) {
    # pairs (fw - fw, fw-rev, rev-rev)
    if (length(primers.1) != length(primers.2)) {
        stop("Both primer vectors should have the same length.")
    }
    idx <- which(primers.1 != "" & primers.2 != "")
    if (length(idx) == 0) {
        return(NULL)
    }
    dimer.data <- native_dimer_data(primers.1[idx], primers.2[idx], pcr,
                                    no.structures = no.structures)
    # return the correct indices:
    dimer.data$Idx1 <- idx[dimer.data$Idx1]
    dimer.data$Idx2 <- idx[dimer.data$Idx2]
    return(dimer.data)
}

#' Cross dimers
#'
#' Computes all possible primer cross-dimers.
#' 
#' @param primers.1 Input primers.
#' @param primers.2 Input primers.
#' @param pcr The PCR conditions as a list, see \code{\link{pcr_list}}.
#' @param annealing.temp Not used: dimers are computed at 37 degrees Celsius.
#' @param check.idx indices of primers for checking cross-dimerization
#' @param no.structures Whether to compute structures of dimers.
#' @param mode 'symmetric', if \code{primers.1} and \code{primers.2}
#' carry the same information (i.e. fw-fw, rev-rev, fw-rev), 'asymetric' else.
#'
#' @return Data frame with potential cross dimers.
#' @keywords internal
get_cross_dimers <- function(primers.1, primers.2, pcr,
                            annealing.temp = NULL, check.idx = NULL, 
                            no.structures = FALSE,
                            mode = c("symmetric", "asymmetric")) {
    mode <- match.arg(mode) 
    if (length(primers.1) == 0 || length(primers.2) == 0) {
        return(NULL)
    }
    #message("Creating dimer combinations ...")
    n1 <- length(primers.1)
    n2 <- length(primers.2)
    all.pairs <- cbind(rep(seq_len(n1), each = n2), rep(seq_len(n2), n1))
    # a primer does not pair with itself here (see the self dimers)
    # symmetric: fw-fw and rev-rev pairs are the same in both orders;
    # asymmetric: fw-rev pairs, where the order matters
    keep <- if (mode == "symmetric") {
        all.pairs[, 2] > all.pairs[, 1]
    } else {
        all.pairs[, 2] != all.pairs[, 1]
    }
    combis <- as.data.frame(all.pairs[keep, , drop = FALSE])
    if (nrow(combis) == 0) {
        return(NULL)
    }
    if (length(check.idx) != 0) {
        combi.idx <- which(apply(combis, 1, function(x) any(x %in% check.idx)))
        combis <- combis[combi.idx, ]
    }
    idx <- which(primers.1[combis[, 1]] != "" & primers.2[combis[, 2]] != "")  # only consider primer pairings representing actual sequences
    if (length(idx) == 0) {
        return(NULL)
    }
    combis <- combis[idx, ]
    result <- native_dimer_data(primers.1[combis[, 1]], primers.2[combis[, 2]],
                                pcr, no.structures)
    result <- result[, c("DeltaG", "Structure", "Idx1", "Idx2")]
    # modify indices from internal index to used index
    result$Idx1 <- combis[, 1][result$Idx1]
    result$Idx2 <- combis[, 2][result$Idx2]
    return(result)
}

#' Self dimers
#'
#' Computes all possible self dimers for the primers in the input data frame.
#'
#' @param primer.df Input primer data frame.
#' @param primer_conc Primer concentration.
#' @param na_salt_conc Sodium ion concentration.
#' @param mg_salt_conc Magensium ion concentration.
#' @param k_salt_conc Potassium ion concentration.
#' @param tris_salt_conc Tris buffer concentration.
#' @param annealing.temp The PCR annealing temperature.
#' @param no.structures Whether dimerization structures shall be outputted.
#' @param dntp_conc dNTP concentration, in mol/l.
#' @return Data frame with thermodynamic information on all self dimers.
#' @keywords internal
compute_all_self_dimers <- function(primer.df, primer_conc, na_salt_conc, 
                     mg_salt_conc, k_salt_conc, tris_salt_conc, annealing.temp = NULL,
                     no.structures = FALSE, dntp_conc = 8e-4) {
    # computes data frame with deltaG values of possible primer self-dimers considers
    # all directions: a primer can bind fw-fw, fw-rev, rev-rev
    #message("Computing self dimers @ ", annealing.temp)
    ions <- pcr_list(primer_conc, na_salt_conc, mg_salt_conc, k_salt_conc,
                     tris_salt_conc, dntp_conc)

    fw.fw <- get_self_dimers(primer.df$Forward, primer.df$Forward, 
                             ions, annealing.temp, no.structures = no.structures)  # fw-fw primer dimers
    if (length(fw.fw) != 0) {
        fw.fw$Direction <- "fw-fw"
    }
    rev.rev <- get_self_dimers(primer.df$Reverse, primer.df$Reverse, 
                               ions, annealing.temp, no.structures = no.structures)  # rev-rev primer dimers
    if (length(rev.rev) != 0) {
        rev.rev$Direction <- "rev-rev"
    }
    fw.rev <- get_self_dimers(primer.df$Forward, primer.df$Reverse, 
                              ions, annealing.temp, no.structures = no.structures)  # fw-rev primer dimers
    if (length(fw.rev) != 0) {
        fw.rev$Direction <- "fw-rev"
    }
    results <- rbind(fw.fw, rev.rev, fw.rev)
    if (length(results) != 0) {
        # remove NAs and add ID
        results <- na.omit(results)
        # results$Idx1 is missing :o
        results$ID <- primer.df$ID[results$Idx1]
    }
    return(results)
}

#' Selection of cross dimer index
#'
#' Select the index with the smallest DeltaG value.
#'
#' @param deltaG Data frame with thermodynamic info.
#' @param primers The corresponding primers.
#'
#' @return The indices with smallest DeltaG for every primer.
#' @keywords internal
select_min_cross_idx <- function(deltaG, primers) {
    # select smallest deltaG idx from data frame of interaction terms, in the order
    # of the primers (NA if nothing is available)
    # rows of each primer, found once (a row belongs to both of its primers)
    rows <- seq_len(nrow(deltaG))
    owner <- c(deltaG$Idx1, deltaG$Idx2)
    by_primer <- split(c(rows, rows), factor(owner, levels = seq_along(primers)))
    sel.idx <- vapply(by_primer, function(idx) {
        if (length(idx) == 0 || all(is.na(deltaG$DeltaG[idx]))) {
            return(NA_integer_)
        }
        # the first row of the smallest energy, in the order of the table
        idx <- sort(unique(idx))
        idx[which.min(deltaG$DeltaG[idx])]
    }, integer(1), USE.NAMES = FALSE)
    return(sel.idx)
}
#' Cross dimerization
#'
#' Compute DeltaG data frame for possible primer cross-dimers.
#'
#' @param primer.df Input primers data frame.
#' @param primer_conc Primer concentration.
#' @param na_salt_conc Sodium ion concentration.
#' @param mg_salt_conc Magensium ion concentration.
#' @param k_salt_conc Potassium ion concentration.
#' @param tris_salt_conc Tris buffer concentration.
#' @param annealing.temp The PCR annealing temperature.
#' @param check.idx Indices of primers for checking cross-dimerization.
#' @param no.structures Whether dimer structures shall not be determined.
#' If \code{TRUE}, structures are not computed resulting in faster runtimes.
#' @param dntp_conc dNTP concentration, in mol/l.
#' @return All cross dimers.
#' @keywords internal
# p.df <- do.call(my_rbind, replicate(30, primer.df, simplify = FALSE))
# X <- compute_all_cross_dimers_unfiltered(p.df, primer_conc, na_salt_conc, mg_salt_conc, k_salt_conc, tris_salt_conc, annealing.temp, check.idx = NULL, no.structures = FALSE)
compute_all_cross_dimers_unfiltered <- function(primer.df, primer_conc, na_salt_conc, 
    mg_salt_conc, k_salt_conc, tris_salt_conc, annealing.temp = NULL, check.idx = NULL,
    no.structures = FALSE, dntp_conc = 8e-4) {
    # computes all combinations of cross dimers: fw-fw, rev-rev, fw-rev
    # check.idx: only compute cross-dimers for a subset of primers
    ions <- pcr_list(primer_conc, na_salt_conc, mg_salt_conc, k_salt_conc,
                     tris_salt_conc, dntp_conc)
    # message("Computing cross dimers @ ", annealing.temp)
    # fw-fw dimers
    fw.fw <- get_cross_dimers(primer.df$Forward, primer.df$Forward, 
                              ions, annealing.temp, check.idx, no.structures)
    if (length(fw.fw) != 0) {
        fw.fw$Direction <- "fw-fw"
    }
    # rev-rev dimers
    rev.rev <- get_cross_dimers(primer.df$Reverse, primer.df$Reverse, 
                                ions, annealing.temp, check.idx, no.structures)
    if (length(rev.rev) != 0) {
        rev.rev$Direction <- "rev-rev"
    }
    # fw-rev dimers
    fw.rev <- get_cross_dimers(primer.df$Forward, primer.df$Reverse, 
                               ions, annealing.temp, check.idx, no.structures,
                               mode = "asymmetric")
    if (length(fw.rev) != 0) {
        fw.rev$Direction <- "fw-rev"
    }
    results <- rbind(fw.fw, rev.rev, fw.rev)
    if (length(results) != 0) {
        # remove NAs and add ID
        results <- na.omit(results)
        results$Primer_1 <- as.character(primer.df$ID[results$Idx1])
        results$Primer_2 <- as.character(primer.df$ID[results$Idx2])
    }
    return(results)
}

#' Self Dimerization.
#'
#' Computes all self dimers in a user-formatted way.
#'
#' @param primer.df Input primer data frame.
#' @param primer_conc Primer concentration.
#' @param na_salt_conc Sodium ion concentration.
#' @param mg_salt_conc Magensium ion concentration.
#' @param k_salt_conc Potassium ion concentration.
#' @param tris_salt_conc Tris buffer concentration.
#' @param annealing.temp The PCR annealing temperature.
#' @param no.structures Whether dimerization structures shall be outputted.
#' @param dntp_conc dNTP concentration, in mol/l.
#' @return A formatted data frame with self-dimerization infos
#' @keywords internal
compute_all_self_dimers_frontend <- function(primer.df, primer_conc, na_salt_conc, 
                                    mg_salt_conc, k_salt_conc, tris_salt_conc, 
                                    annealing.temp = NULL, no.structures = FALSE, dntp_conc = 8e-4) {
    self.dimers <- compute_all_self_dimers(primer.df, primer_conc, na_salt_conc, 
                                           mg_salt_conc, k_salt_conc, tris_salt_conc, annealing.temp, no.structures = no.structures,
                                           dntp_conc = dntp_conc)
    # select lowest energy binding mode of a self-dimer:
    self.dimers <- ddply(self.dimers, c("Idx1"), function(x) arrange(x, substitute(DeltaG))[1, ]) # i should retain the self primer index, right?
    if (length(self.dimers) == 0 || nrow(self.dimers) == 0) {
        return(NULL)
    }
    self.dimers <- self.dimers[, c("DeltaG", "Structure", "Idx1", "Idx2")]
    # one row per primer, in the order of the primers: a primer without a
    # computable energy (e.g. too long) has NA entries
    self.dimers <- self.dimers[match(seq_len(nrow(primer.df)),
                                     self.dimers$Idx1), , drop = FALSE]
    rownames(self.dimers) <- NULL
    colnames(self.dimers) <- paste0("Self_Dimer_", colnames(self.dimers))
    return(self.dimers)
}
#' Cross Dimerization.
#'
#' Computes all cross dimers in a user-formatted way.
#'
#' @param primer.df Input primer data frame.
#' @param primer_conc Primer concentration.
#' @param na_salt_conc Sodium ion concentration.
#' @param mg_salt_conc Magensium ion concentration.
#' @param k_salt_conc Potassium ion concentration.
#' @param tris_salt_conc Tris buffer concentration.
#' @param annealing.temp The PCR annealing temperature.
#' @param no.structures Whether to compute structures of dimers.
#' @param dntp_conc dNTP concentration, in mol/l.
#' @return A formatted data frame with cross-dimerization infos
#' @keywords internal
compute_all_cross_dimers_frontend <- function(primer.df, primer_conc, na_salt_conc, 
    mg_salt_conc, k_salt_conc, tris_salt_conc, annealing.temp = NULL, no.structures = FALSE, dntp_conc = 8e-4) {
    # computes all combinations of cross dimers: fw-fw, rev-rev, fw-rev
    results <- compute_all_cross_dimers_unfiltered(primer.df, primer_conc, na_salt_conc, 
        mg_salt_conc, k_salt_conc, tris_salt_conc, annealing.temp, no.structures = no.structures,
        dntp_conc = dntp_conc)
    sel.cols <-  c("DeltaG", "Structure", "Idx1", "Idx2")
    result.cols <- paste0("Cross_Dimer_", sel.cols)
    if (length(results) == 0) {
        # no cross dimers found
        count <- nrow(primer.df)
        out <- data.frame(Cross_Dimer_DeltaG = rep(0, count),
                   Cross_Dimer_Structure = rep("", count),
                   Cross_Dimer_Idx1 = rep(NA, count),
                   Cross_Dimer_Idx2 = rep(NA, count),
                   stringsAsFactors =  FALSE)
        return(out)
    }
    sel.idx <- select_min_cross_idx(results, primer.df$Forward)
    result <- results[sel.idx, sel.cols]
    colnames(result) <- result.cols
    rownames(result) <- NULL
    return(result)
}
