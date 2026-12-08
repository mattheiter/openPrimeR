# Extracted from test_design_settings.R:71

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
settings <- suppressMessages(read_settings(shipped("A_Taq_PCR_design.xml")))
conOptions(settings)$amplicon_min <- 1200
expect_error(openPrimeR:::design_options(settings), "amplicon")
