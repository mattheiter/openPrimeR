# The store of the properties of primers (ticket E5-01): every value is computed
# at most once, by the core, whoever asks for it.

#' Store of Primer Properties
#'
#' Holds the sequences of primers and, for each property and set of conditions,
#' the values computed so far. Asking again for a value, with the same
#' conditions, returns it without computing it. Identical sequences share their
#' values.
#'
#' The properties are \code{length}, \code{gc_clamp}, \code{gc_ratio},
#' \code{runs} and \code{repeats} (from the sequence alone),
#' \code{melting_lowest} and \code{melting_highest} (melting temperature in
#' degrees Celsius), \code{hairpin} (free energy in kcal/mol at
#' \code{temperature}) and \code{self_dimer} (free energy in kcal/mol at
#' \code{temperature}). Sequences are read from 5' to 3', whatever the
#' direction of the primer.
#'
#' @param sequences Primer sequences, 5' to 3', in IUPAC codes.
#' @return \code{property_store} returns the store.
#' @keywords internal
property_store <- function(sequences) {
    sequences <- as.character(sequences)
    structure(list(pointer = rcpp_store_new(sequences)),
        class = "property_store")
}

#' @param store A store of primer properties.
#' @param property The name of the property.
#' @param pcr The PCR conditions of a \code{DesignSettings} object.
#' @param temperature The temperature in degrees Celsius, for the properties
#' that are free energies.
#' @param rows The rows of the primers, counted from 1; all if \code{NULL}.
#' @param timeout Seconds after which the computation stops with an error.
#' @return \code{store_values} returns the values, \code{NA} where there is
#' none.
#' @rdname property_store
#' @keywords internal
store_values <- function(store, property, pcr, temperature = 37, rows = NULL,
    timeout = Inf) {
    rcpp_store_values(store$pointer, property, pcr_concentrations(pcr),
        temperature + 273.15, as.integer(rows), core_threads(), timeout)
}

#' @return \code{store_info} returns a list with the number of rows and of
#' distinct sequences, the memory in bytes, the number of values computed for
#' each property and a data frame of the columns.
#' @rdname property_store
#' @keywords internal
store_info <- function(store) {
    rcpp_store_info(store$pointer)
}
