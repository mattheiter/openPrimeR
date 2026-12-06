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

#' @param limits A named list of limits: each element is a numeric vector
#' \code{c(min, max)}, \code{NA} for no limit, named by the property.
#' @return \code{store_tiered} returns a list: \code{failed}, for each row
#' the name of the first limit it fails (\code{NA} if it passes all), and
#' \code{evaluated}, the number of rows each property was computed for. The
#' cheap properties are checked first, the expensive ones only for the rows that
#' remain.
#' @rdname property_store
#' @keywords internal
store_tiered <- function(store, limits, pcr, temperature = 37, rows = NULL,
    timeout = Inf) {
    properties <- names(limits)
    lower <- vapply(limits, function(l) as.numeric(l[1]), numeric(1))
    upper <- vapply(limits, function(l) as.numeric(l[2]), numeric(1))
    found <- rcpp_store_tiered(store$pointer, as.integer(rows), properties,
        unname(lower), unname(upper), pcr_concentrations(pcr),
        temperature + 273.15, core_threads(), timeout)
    # the core reports the number of the limit in input order
    failed <- ifelse(is.na(found$failed), NA_character_,
        properties[found$failed])
    evaluated <- stats::setNames(found$evaluated, properties)
    list(failed = failed, evaluated = evaluated)
}

#' @return \code{store_info} returns a list with the number of rows and of
#' distinct sequences, the memory in bytes, the number of values computed for
#' each property and a data frame of the columns.
#' @rdname property_store
#' @keywords internal
store_info <- function(store) {
    rcpp_store_info(store$pointer)
}

# The store of the session: what evaluation, filtering and scoring compute for a
# primer is kept here, so that it is computed once. It starts afresh when it
# holds more than this many distinct primers.
session_store_limit <- 2e6
session_store_env <- new.env(parent = emptyenv())

#' @return \code{session_store} returns the store of the session.
#' @rdname property_store
#' @keywords internal
session_store <- function() {
    store <- session_store_env$store
    if (is.null(store) || store_info(store)$distinct > session_store_limit) {
        store <- property_store(character(0))
        session_store_env$store <- store
    }
    store
}

#' Discard everything the store of the session has computed.
#' @rdname property_store
#' @keywords internal
reset_session_store <- function() {
    session_store_env$store <- NULL
    invisible(NULL)
}

#' @param sequences Primer sequences, 5' to 3'. Empty or missing sequences have
#' the values of an empty primer.
#' @return \code{primer_property} returns the values of a property for the
#' sequences, from the store of the session.
#' @rdname property_store
#' @keywords internal
primer_property <- function(sequences, property, pcr, temperature = 37) {
    sequences <- core_sequences(sequences, "primer")
    sequences[is.na(sequences)] <- ""
    if (length(sequences) == 0) {
        return(numeric(0))
    }
    store <- session_store()
    rows <- rcpp_store_add(store$pointer, sequences)
    store_values(store, property, pcr, temperature, rows)
}

#' @param properties Names of the properties.
#' @return \code{primer_properties} returns a data frame with a column for each
#' of several properties, from the store of the session.
#' @rdname property_store
#' @keywords internal
primer_properties <- function(sequences, properties, pcr, temperature = 37) {
    sequences <- core_sequences(sequences, "primer")
    sequences[is.na(sequences)] <- ""
    if (length(sequences) == 0) {
        # no rows would mean all rows of the store
        empty <- rep(list(numeric(0)), length(properties))
        return(as.data.frame(stats::setNames(empty, properties)))
    }
    store <- session_store()
    rows <- rcpp_store_add(store$pointer, sequences)
    values <- lapply(properties, function(property) {
        store_values(store, property, pcr, temperature, rows)
    })
    names(values) <- properties
    as.data.frame(values, stringsAsFactors = FALSE)
}
