# R side of the native core: argument checks around the bindings of
# src/bind_core.cpp. Internal functions only.

#' Sequences for the native core
#'
#' @param x A character vector or a \code{\link[Biostrings]{XStringSet}}.
#' @param what What the sequences are, for error messages.
#'
#' @return A character vector with the names of \code{x}.
#' @keywords internal
core_sequences <- function(x, what = "sequence") {
    if (methods::is(x, "XStringSet")) {
        sequences <- as.character(x)
        names(sequences) <- names(x)
        return(sequences)
    }
    if (!is.character(x)) {
        stop("Please supply ", what, "s as characters or an XStringSet.")
    }
    x
}

#' Number of threads of the native core
#'
#' The number set with \code{\link{parallel_setup}}, or else all physical
#' cores, fewer if the working memory of the threads would not fit into the
#' available memory.
#'
#' @param shared_bytes Memory needed whatever the number of threads.
#' @param bytes_per_thread Working memory of each thread.
#'
#' @return The number of threads.
#' @keywords internal
core_threads <- function(shared_bytes = 0, bytes_per_thread = 0) {
    requested <- getOption("openPrimeR.threads", 0)
    choice <- rcpp_choose_threads(requested, shared_bytes, bytes_per_thread)
    threads <- choice$threads
    if (choice$limited_by_memory) {
        message(
            "Using ", threads, " of ", choice$physical_cores, " threads: ",
            "more would not fit into the available memory."
        )
    }
    # R's checks allow two cores only
    limit <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_"))
    if (!limit %in% c("", "false")) {
        threads <- min(threads, 2L)
    }
    threads
}

#' Reverse complement of IUPAC sequences
#'
#' @param x Sequences as characters or an \code{XStringSet}.
#'
#' @return The reverse complements in upper case, with the names of \code{x}.
#' @keywords internal
core_reverse_complement <- function(x) {
    rcpp_reverse_complement(core_sequences(x))
}

#' Occupy the thread pool
#'
#' Does nothing but wait, to test interrupts and time limits.
#'
#' @param items Number of work items.
#' @param milliseconds Time per item.
#' @param threads Number of threads.
#' @param timeout Time limit in seconds.
#'
#' @return \code{items}.
#' @keywords internal
core_wait <- function(items, milliseconds, threads = 1, timeout = Inf) {
    rcpp_wait(items, milliseconds, threads, timeout)
}

#' Properties that follow from primer sequences
#'
#' Length, GC clamp, GC ratio, longest run of one base and most dinucleotide
#' repeats of IUPAC sequences. \code{src/core/string_properties.hpp} says how
#' the variants of a degenerate primer are summarized.
#'
#' @param x Sequences as characters or an \code{XStringSet}.
#'
#' @return A list of numeric vectors \code{length}, \code{gc_clamp},
#' \code{gc_ratio}, \code{runs} and \code{repeats}.
#' @keywords internal
core_string_properties <- function(x) {
    x <- core_sequences(x)
    # starting threads costs more than a few sequences do
    threads <- if (length(x) > 4096) core_threads() else 1L
    rcpp_string_properties(x, threads)
}
