testthat::local_edition(3)

# sets options for one test and restores them afterwards
local_threads <- function(value, env = parent.frame()) {
    old <- options(openPrimeR.threads = value)
    do.call(on.exit, list(substitute(options(old)), add = TRUE), envir = env)
}

test_that("sequences pass to the core and back", {
    data(Ippolito, package = "openPrimeR", envir = environment())
    sequences <- Biostrings::DNAStringSet(template.df$Sequence)
    names(sequences) <- template.df$ID
    expected <- as.character(Biostrings::reverseComplement(sequences))
    expect_identical(openPrimeR:::core_reverse_complement(sequences), expected)

    iupac <- c(a = "acgtryswkmbdhvn", b = "")
    expect_identical(
        openPrimeR:::core_reverse_complement(iupac),
        c(a = "NBDHVKMWSRYACGT", b = "")
    )
    expect_identical(openPrimeR:::core_reverse_complement(character(0)),
        character(0))
})

test_that("errors of the core become R errors that name the sequence", {
    expect_error(
        openPrimeR:::core_reverse_complement(c(x = "ac-t")),
        "sequence 'x': invalid symbol '-' at position 3"
    )
    expect_error(
        openPrimeR:::core_reverse_complement(c("a", "q")),
        "sequence 'sequence 2'"
    )
    expect_error(openPrimeR:::core_reverse_complement(c("a", NA)),
        "sequence 2 is NA")
    expect_error(openPrimeR:::core_reverse_complement(1), "characters")
})

test_that("the thread count follows the settings", {
    local_threads(3)
    expect_identical(openPrimeR:::core_threads(), 3L)
    options(openPrimeR.threads = NULL)
    detected <- openPrimeR:::rcpp_choose_threads(0, 0, 0)
    expect_gte(detected$physical_cores, 1)
    expect_lte(openPrimeR:::core_threads(), detected$physical_cores)
    # working memory that cannot fit leaves one thread, and says so
    if (detected$physical_cores > 1 && detected$available_memory > 0) {
        expect_message(
            threads <- openPrimeR:::core_threads(bytes_per_thread = 1e15),
            "available memory"
        )
        expect_identical(threads, 1L)
    }
})

test_that("parallel_setup sets the threads of the core", {
    local_threads(NULL)
    old <- options(mc.cores = getOption("mc.cores"))
    on.exit(options(old), add = TRUE)
    suppressMessages(suppressWarnings(parallel_setup(1)))
    expect_identical(openPrimeR:::core_threads(), 1L)
    suppressMessages(suppressWarnings(parallel_setup()))
    expect_null(getOption("openPrimeR.threads"))
    expect_error(parallel_setup("two"), "numeric")
    expect_error(parallel_setup(0), "at least 1")
    suppressMessages(suppressWarnings(parallel_setup(2)))
    options(openPrimeR.threads = NULL)
})

test_that("a core computation runs and keeps its time limit", {
    expect_identical(openPrimeR:::core_wait(20, 1, threads = 2), 20L)
    elapsed <- system.time(
        expect_error(
            openPrimeR:::core_wait(60000, 1, threads = 2, timeout = 0.2),
            "time limit"
        )
    )[["elapsed"]]
    expect_lt(elapsed, 10)
})

test_that("a running core computation can be interrupted", {
    skip_on_os("windows")
    # a process started in the background (nohup, a detached check run)
    # inherits "ignore SIGINT": the signal can then not be sent
    status <- tryCatch(readLines("/proc/self/status"), error = function(e) "")
    ignored <- sub("^SigIgn:\\s*", "", grep("^SigIgn:", status, value = TRUE))
    if (length(ignored) == 1L && nchar(ignored) > 0L) {
        low <- strtoi(substring(ignored, nchar(ignored)), 16L)
        skip_if(bitwAnd(low, 2L) > 0L, "SIGINT is ignored in this process")
    }
    system(sprintf("(sleep 1; kill -INT %d)", Sys.getpid()), wait = FALSE)
    elapsed <- system.time(
        outcome <- tryCatch(
            {
                openPrimeR:::core_wait(60000, 1, threads = 2)
                "finished"
            },
            interrupt = function(condition) "interrupted"
        )
    )[["elapsed"]]
    expect_identical(outcome, "interrupted")
    expect_lt(elapsed, 10)
    # and the core works afterwards
    expect_identical(openPrimeR:::core_wait(5, 1, threads = 2), 5L)
})

test_that("limits and timeouts of the bindings are checked", {
    expect_error(openPrimeR:::rcpp_choose_threads(0L, NaN, 0), "not negative")
    expect_error(openPrimeR:::rcpp_choose_threads(0L, -1, 0), "not negative")
    # no limit: Inf is the largest number, not undefined
    expect_no_error(openPrimeR:::rcpp_choose_threads(0L, Inf, 0))
    primers <- c("caggtgcagctggtggagtc")
    pcr <- c(0, 0.0015, 0.05, 0, 0.0008, 2e-7, 1e-11)
    expect_no_error(openPrimeR:::rcpp_melting_temperatures(primers, pcr, 1L))
    # a primer of 70 bases has no melting temperature
    long <- paste(rep("acgtgcatgc", 7), collapse = "")
    found <- openPrimeR:::rcpp_melting_temperatures(long, pcr, 1L)
    expect_true(is.na(found$lowest))
})
