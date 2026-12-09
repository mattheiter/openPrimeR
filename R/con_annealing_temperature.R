######
# Constraint: annealing temperature
########
#' Annealing temperature.
#'
#' Identifies the optimal annealing temperature of a set of primers.
#' If primers cover template sequences, the annealing temperature
#' is computed using Rychlik's formula.
#' Otherwise, the annealing temperature is determined using the
#' rule of thumb based on the melting temperatures of the primers.
#'
#' @param primer.df Primer data frame.
#' @param mode.directionality Primer directionality.
#' @param template.df Template data frame
#' @param na_salt_conc Sodium ion concentration.
#' @param mg_salt_conc Magensium ion concentration.
#' @param k_salt_conc Potassium ion concentration.
#' @param tris_salt_conc Tris buffer concentration.
#' @param primer_conc Primer concentration.
#' @param dntp_conc dNTP concentration, in mol/l.
#' @return The optimal annealing temperature.
#' @keywords internal
compute_annealing_temp <- function(primer.df, mode.directionality, 
                      template.df, na_salt_conc, mg_salt_conc, k_salt_conc, 
                      tris_salt_conc, primer_conc, dntp_conc = 8e-4) {
    
    if (length(primer.df) == 0) {
        # can't suggest an annealing temperature
        return(NULL)
    }
    if (length(primer.df) != 0) {
        compute.idx <- seq_len(nrow(primer.df))
    }
    if ("melting_temp" %in% colnames(primer.df)) {
        compute.idx <- which(is.na(primer.df$melting_temp))
    }
    if (length(compute.idx) != 0) {
        # compute melting temps
         melting.temps <- compute_melting_temps(primer.df[compute.idx,], primer_conc, 
            na_salt_conc, mg_salt_conc, k_salt_conc, tris_salt_conc, 
            mode.directionality, dntp_conc)
        p.df <- update.constraint.values(primer.df[compute.idx, ], melting.temps)
        if ("melting_temp" %in% colnames(primer.df)) {
            # overwrite existing MELT entries with new rows
            primer.df[compute.idx, ] <- p.df
        } else {
            # add the columns to the data frame
            primer.df <- cbind(primer.df, p.df)
        }
    } 
    Ta <- annealing_temp_rule_of_thumb(primer.df$melting_temp)
    return(Ta)
}

#' Rule of thumb for annealing temperature
#'
#' Computes the annealing temperature using a rule of thumb
#' 
#' @param melting.temp Melting temperatures of primers
#' 
#' @return The annealing temperature corresponding to the input melting temperature.
#' @keywords internal
annealing_temp_rule_of_thumb <- function(melting.temp) {
    if (length(melting.temp) == 0 || all(is.na(melting.temp ))) {
        return(NA)
    }
    Ta <- melting.temp - 5
    return(Ta)
}

