context("Examples and deprecation")

test_that("no example uses something that is deprecated", {
    skip_unless_integration()
    db <- tools::Rd_db("openPrimeR")
    found <- character(0)
    for (name in names(db)) {
        out <- tempfile(fileext = ".R")
        suppressWarnings(tools::Rd2ex(db[[name]], out))
        if (!file.exists(out)) {
            next
        }
        notice <- function(w) {
            text <- conditionMessage(w)
            if (grepl("is deprecated in openPrimeR", text, fixed = TRUE)) {
                found <<- c(found, paste0(name, ": ", conditionMessage(w)))
            }
            invokeRestart("muffleWarning")
        }
        withCallingHandlers(
            suppressMessages(utils::capture.output(
                source(out, local = new.env(parent = globalenv())))),
            warning = notice)
    }
    expect_equal(found, character(0))
})
