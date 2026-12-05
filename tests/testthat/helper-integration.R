# Slow end to end tests run only on request, with OPENPRIMER_INTEGRATION=1
skip_unless_integration <- function() {
    testthat::skip_if_not(
        identical(Sys.getenv("OPENPRIMER_INTEGRATION"), "1"),
        "integration test; set OPENPRIMER_INTEGRATION=1"
    )
}
