# Reproductions of the v1 bugs listed in dev/v2-roadmap.md (ticket E0-07).
# Each test states the CORRECT behaviour. While the bug exists the test is
# reported as skipped; once the behaviour is right it fails, so that the marker
# gets removed. Set OPENPRIMER_SHOW_KNOWN_BUGS=1 to see the real failures.

context("Known v1 bugs")

known_bug <- function(id, code) {
    if (nzchar(Sys.getenv("OPENPRIMER_SHOW_KNOWN_BUGS"))) {
        return(code)
    }
    holds <- tryCatch({
        withCallingHandlers(code,
            expectation_failure = function(e) stop("known bug"))
        TRUE
    }, error = function(e) {
        if (identical(conditionMessage(e), "known bug")) FALSE else stop(e)
    })
    if (holds) {
        fail(paste(id, "appears to be fixed: remove the known_bug marker."))
    }
    skip(paste("known v1 bug", id))
}

test_that("B1: relaxation never moves a constraint beyond its limit", {
    start <- list(self_dimerization = c(min = -6))
    limit <- list(self_dimerization = c(min = -8))
    current <- start
    for (i in 1:6) {
        current <- set.new.limits(current, limit, start)
    }
    known_bug("B1",
        expect_gte(unname(current$self_dimerization["min"]), -8))
})

test_that("B2: greedy selects nothing if every candidate cross-dimerizes", {
    local_mocked_bindings(
        compute.all.cross.dimers = function(...) data.frame(DeltaG = -20),
        my_rbind = function(x, y) rbind(x, y), .package = "openPrimeR")
    selected <- data.frame(Identifier = "a", primer_coverage = 3)
    candidates <- data.frame(Identifier = c("b", "c"),
        primer_coverage = c(2, 2))
    result <- select.best.primer.idx(selected, candidates, -5, 55,
        0, 0, 0, 0, 0)
    known_bug("B2", expect_length(result$sel_idx, 0))
})

covered <- function(cvg, selected) {
    which(rowSums(cvg[, selected, drop = FALSE]) > 0)
}

test_that("B3: removing redundant primers keeps coverage", {
    # primer 3 is redundant; primers 2 and 4 are needed
    cvg <- cbind(c(0, 0, 0), c(1, 1, 0), c(1, 0, 0), c(0, 0, 1))
    kept <- remove.redundant.cols(c(2, 3, 4), cvg)
    known_bug("B3", expect_equal(covered(cvg, kept), 1:3))
})

test_that("B3: a redundant primer is removed when all are replaceable", {
    # any two of primers 6, 7 and 8 cover everything; the others cover nothing
    cvg <- cbind(matrix(0, 3, 5), c(1, 1, 0), c(0, 1, 1), c(1, 0, 1))
    kept <- remove.redundant.cols(c(6, 7, 8), cvg)
    expect_equal(covered(cvg, kept), 1:3)
    known_bug("B3", expect_length(kept, 2))
})

test_that("B4: dinucleotide repeats are computed for reverse primers", {
    primer.df <- data.frame(ID = "p", Identifier = "p", Forward = "",
        Reverse = "atatatatatgcgcaagc", Direction = "rev",
        stringsAsFactors = FALSE)
    values <- compute.constraints(primer.df, "rev", NULL,
        read_settings(system.file(
            "extdata", "settings", "C_Taq_PCR_high_stringency.xml",
            package = "openPrimeR"
        )),
        active.constraints = "no_repeats")
    # fixed with the native string constraints (E2-06)
    expect_equal(unname(as.numeric(values$no_repeats_rev)), 5)
})

test_that("B5: pair duplex energy uses the values of the same template", {
    energies <- list(c(-1, -2), c(-0.5, -9))  # forward, then reverse
    calls <- 0
    local_mocked_bindings(get_duplex_events = function(df, ...) {
        calls <<- calls + 1
        data.frame(df, DeltaG = energies[[calls]])
    }, .package = "openPrimeR")
    template.df <- data.frame(
        Sequence = rep(strrep("acgtacgtac", 6), 2), stringsAsFactors = FALSE)
    template.df$Identifier <- c("t1", "t2")
    local_mocked_bindings(
        covered.seqs.to.idx = function(...) list(1:2),
        compute.sodium.equivalent.conc = function(...) 0.1,
        PCR = function(...) list(), .package = "openPrimeR")
    primer.df <- data.frame(Identifier = "p", Direction = "both",
        Forward = "acgtacgtac", Reverse = "gtacgtacgt", Covered_Seqs = "1,2",
        Binding_Position_Start_fw = "1,1", Binding_Position_End_fw = "10,10",
        Binding_Position_Start_rev = "41,41",
        Binding_Position_End_rev = "50,50", stringsAsFactors = FALSE)
    result <- get.duplex.energies(primer.df, template.df, 55, NULL)
    known_bug("B5", expect_equal(result[[1]], c(-1, -9)))
})

test_that("B6: the allowed region is checked against the event's template", {
    # the same position bound on two templates; only template 2 allows it
    template.df <- data.frame(ID = c("a", "b"), Identifier = c(11L, 12L),
        Sequence = rep(paste0(strrep("t", 49), "acgtacgtacgtacgtac"), 2),
        Allowed_Start_fw = c(1L, 40L), Allowed_End_fw = c(30L, 67L),
        Allowed_Start_rev = c(1L, 1L), Allowed_End_rev = c(10L, 10L),
        stringsAsFactors = FALSE)
    primer.df <- data.frame(ID = "p", Identifier = "p",
        Forward = "acgtacgtacgtacgtac", Reverse = "", Direction = "fw",
        stringsAsFactors = FALSE)
    result <- evaluate.basic.cvg(template.df, primer.df, "fw", 0, 0, "within")
    # fixed with the native binding search (E3-07)
    expect_equal(result$Covered_Seqs, "12")
    expect_equal(result$Off_Covered_Seqs, "11")
})

test_that("B7: tree initialization passes IDs and groups in order", {
    # static check of the call inside create.primers.tree
    calls <- list()
    walk <- function(e) {
        if (is.call(e)) {
            if (identical(e[[1]], as.name("create.primers.naive"))) {
                calls[[length(calls) + 1]] <<- e
            }
            for (i in seq_along(e)) {
                if (!identical(e[[i]], quote(expr = ))) walk(e[[i]])
            }
        }
    }
    walk(body(create.primers.tree))
    expect_length(calls, 1)
    args <- match.call(create.primers.naive, calls[[1]])
    known_bug("B7",
        expect_match(paste(deparse(args$seq.IDs), collapse = ""), "seq.IDs"))
})

test_that("B9: cross dimers are reduced to the strongest one per pair", {
    skip_if(packageVersion("dplyr") < "1.2.0", "B9 needs dplyr 1.2.0 or later")
    results <- data.frame(Idx1 = c(1, 1), Idx2 = c(2, 2), DeltaG = c(-1, -3))
    worst <- tryCatch(compute.all.cross.dimers(NULL, results = results),
        error = function(e) NULL)
    known_bug("B9", expect_equal(worst$DeltaG, -3))
})

test_that("H1: melting temperature relaxation ends if the window is fixed", {
    data(Ippolito)
    fixed <- c(min = 0, max = 5)
    constraints(settings)$melting_temp_diff <- fixed
    constraintLimits(settings)$melting_temp_diff <- fixed
    # one target temperature whose window cannot reach the required coverage
    target <- data.frame(target_Tm = max(primer.df$melting_temp),
        annealing_temp = 55)
    brackets <- list(df = target)
    outcome <- tryCatch({
        setTimeLimit(elapsed = 15, transient = TRUE)
        suppressMessages(
            compute.Tm.sets(primer.df, template.df, brackets, settings, "fw",
                200, 1, 0, 1.5, 50, 0, 7, 1, TRUE, "within", NULL,
                opti.mode = TRUE, required.cvg = 1)
        )
        "returned"
    }, error = conditionMessage)
    setTimeLimit()
    known_bug("H1", expect_equal(outcome, "returned"))
})

test_that("B10: several primers can be plotted at once", {
    data(Ippolito)
    outcome <- tryCatch({
        get_plot_primer_data(primer.df, template.df,
            primer.df$Identifier[1:2], "fw")
        "returned"
    }, error = conditionMessage)
    known_bug("B10", expect_equal(outcome, "returned"))
})
