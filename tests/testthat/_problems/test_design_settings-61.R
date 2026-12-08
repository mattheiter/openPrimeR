# Extracted from test_design_settings.R:61

# prequel ----------------------------------------------------------------------
context("Design values as settings")
shipped <- function(name) {
    system.file("extdata", "settings", name, package = "openPrimeR")
}
defaults <- function() openPrimeR:::design_options()
coverage_of <- function(primers, templates, settings, ...) {
    only <- "primer_coverage"
    run <- function() {
        check_constraints(primers, templates, settings, only, ...)
    }
    suppressWarnings(run())
}

# test -------------------------------------------------------------------------
data(Ippolito, envir = environment())
expect_equal(openPrimeR:::design_options(settings), defaults())
