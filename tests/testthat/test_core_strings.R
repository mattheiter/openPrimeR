testthat::local_edition(3)

test_that("native string properties summarize degenerate primers", {
    values <- openPrimeR:::core_string_properties(
        c("CGAGTAGTMC", "atatSS", "")
    )
    expect_identical(values$length, c(10, 6, 0))
    expect_identical(values$gc_clamp, c(1, 2, 0))
    expect_equal(values$gc_ratio, c(0.55, 2 / 6, 0))
    expect_identical(values$runs, c(2, 2, 0)) # M can extend the C to CC
    expect_identical(values$repeats, c(1, 2, 0))
})

test_that("forward and reverse primers are treated alike", {
    settings <- read_settings(system.file(
        "extdata", "settings", "C_Taq_PCR_high_stringency.xml",
        package = "openPrimeR"
    ))
    sequences <- c("atatatatatgcgcaagc", "ggggcatcgacgacggcc")
    primer.df <- data.frame(
        ID = c("a", "b"), Identifier = c("a", "b"), Forward = sequences,
        Reverse = rev(sequences), Direction = "both",
        stringsAsFactors = FALSE
    )
    constraints <- c("gc_clamp", "gc_ratio", "no_runs", "no_repeats")
    values <- openPrimeR:::compute.constraints(primer.df, "both", NULL,
        settings, active.constraints = constraints)
    for (constraint in constraints) {
        expect_identical(
            values[[paste0(constraint, "_rev")]],
            rev(values[[paste0(constraint, "_fw")]])
        )
    }
})
