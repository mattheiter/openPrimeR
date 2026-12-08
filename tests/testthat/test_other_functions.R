# The other evaluation functions (ticket E5-09): what stays, and what is gone.

context("Other evaluation functions")

test_that("restriction sites are found without external tools", {
    data(Ippolito)
    primers <- primer.df[1, ]
    primers$Forward <- "CAGGGAATTCGTGCAGCTGG"
    warned <- character()
    found <- withCallingHandlers(
        check_restriction_sites(primers, template.df[1:3]),
        warning = function(w) {
            warned <<- c(warned, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    expect_true(any(grepl("deprecated", warned)))
    expect_true(any(grepl("EcoRI", warned)))
    expect_equal(as.character(found$Enzyme), "EcoRI")
    expect_equal(found$Direction, "fw")
    none <- suppressWarnings(
        check_restriction_sites(primer.df[1, ], template.df[1:10]))
    expect_equal(nrow(none), 0)
})

test_that("the degeneracy of sequences is the number of variants", {
    expect_equal(score_degen(strsplit(c("acgt", "acgn", "nnrt"), "")),
        c(1, 4, 32))
})

test_that("primer_significance is deprecated", {
    data(Ippolito)
    expect_warning(try(primer_significance(primer.df, "set"), silent = TRUE),
        "deprecated")
})

test_that("classify_design_problem is removed", {
    namespace <- asNamespace("openPrimeR")
    expect_false("classify_design_problem" %in% getNamespaceExports(namespace))
    defined <- exists("classify_design_problem", envir = namespace,
        inherits = FALSE)
    expect_false(defined)
})
