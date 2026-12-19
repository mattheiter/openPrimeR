# Fixes of the release audit (ticket E10-20).

context("Release audit fixes")

with_options <- function(settings, ...) {
    given <- conOptions(settings)
    values <- list(...)
    for (name in names(values)) {
        given[[name]] <- values[[name]]
    }
    conOptions(settings) <- given
    settings
}

test_that("check_constraints stops for an empty template set", {
    use_ippolito()
    expect_error(
        suppressMessages(check_constraints(primer.df[1:3, ], template.df[0, ],
                settings)),
        "template set is empty")
})

test_that("check_constraints explains a NULL design result", {
    use_ippolito()
    expect_error(check_constraints(NULL, template.df, settings),
        "design_primers\\(\\) returns NULL")
})

test_that("design_primers returns NULL with a warning for short regions", {
    use_ippolito()
    short <- template.df[1:5, ]
    short$Allowed_End_fw <- short$Allowed_Start_fw
    expect_warning(
        found <- suppressMessages(design_primers(short, "fw", settings)),
        "No primers could be designed")
    expect_null(found)
})

test_that("max_primers_per_reaction must be a whole number", {
    use_ippolito()
    options <- function(...) {
        openPrimeR:::design_options(with_options(settings, ...))
    }
    expect_error(options(max_primers_per_reaction = 2.5), "whole number")
    expect_equal(options(max_primers_per_reaction = 7)$max.per.reaction, 7L)
})

test_that("a seed outside the integer range is an error", {
    use_ippolito()
    options <- function(...) {
        openPrimeR:::design_options(with_options(settings, ...))
    }
    expect_error(options(seed = 3e9), "'seed' must be a whole")
    expect_error(options(seed = -3e9), "'seed' must be a whole")
    expect_equal(options(seed = 5)$seed, 5L)
})

test_that("the division into pools accepts the extreme seeds", {
    blocks <- lapply(1:6, function(i) i)
    energy <- matrix(0, 6, 6)
    cover <- matrix(TRUE, 6, 1)
    for (seed in c(-.Machine$integer.max, .Machine$integer.max)) {
        placed <- openPrimeR:::rcpp_divide_pools(blocks, 1:6, 1:6, cover, 1,
            energy, -11, 3L, TRUE, seed, Inf)
        expect_length(placed$at, 6)
    }
})

test_that("the key of a set does not depend on the collation locale", {
    primers <- data.frame(ID = c("IGHV1_fw_01", "IGHV1-2_fw_01", "ighv1_fw_02"),
        Forward = "ACGT", Reverse = "", stringsAsFactors = FALSE)
    whole <- paste(primers$ID, primers$Forward, primers$Reverse)
    expect_identical(openPrimeR:::set_key(primers),
        sort(whole, method = "radix"))
    expect_identical(openPrimeR:::set_key(primers)[1],
        "IGHV1-2_fw_01 ACGT ")
})

test_that("a tail with many ambiguity codes is refused, N is fine", {
    expect_match(openPrimeR:::tail_problem("nonbinding_tail_fw",
            "RYRYRYRYRYRYRY"), "more than 64 variants")
    expect_null(openPrimeR:::tail_problem("nonbinding_tail_fw",
            "TCGTCGGCAGCGTCAGNNNNNNNNNN"))
    expect_null(openPrimeR:::tail_problem("nonbinding_tail_fw", "RYRYRY"))
})

test_that("a settings file with another root names the problem briefly", {
    file <- tempfile(fileext = ".xml")
    on.exit(unlink(file))
    writeLines(c("<?xml version=\"1.0\"?>",
            "<settings><constraints/></settings>"), file)
    err <- tryCatch(suppressMessages(read_settings(file)),
        error = function(e) conditionMessage(e))
    expect_match(err, "Error while parsing settings XML file")
    expect_false(grepl("XML_SCHEMAV", err))
})
