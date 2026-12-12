context("Conversions without warnings")

test_that("as_number gives NA for text that is not a number, without warning", {
    text <- c("1", " 2.5 ", "-3e2", ".5", "a", "", NA, "1,2", "Inf")
    expect_silent(out <- openPrimeR:::as_number(text))
    expect_equal(out, c(1, 2.5, -300, 0.5, NA, NA, NA, NA, Inf))
    expect_equal(openPrimeR:::as_number(c(1L, 2L)), c(1, 2))
    expect_equal(openPrimeR:::as_number(character(0)), numeric(0))
})

test_that("as_count truncates and gives NA for what does not fit", {
    text <- c("3", "3.7", "-2.5", "x", "1e12", NA)
    expect_silent(out <- openPrimeR:::as_count(text))
    expect_equal(out, c(3L, 3L, -2L, NA, NA, NA))
})

test_that("smallest and largest give Inf without values, without warning", {
    expect_silent(lo <- openPrimeR:::smallest(c(NA_real_, NA_real_)))
    expect_silent(hi <- openPrimeR:::largest(numeric(0)))
    expect_equal(c(lo, hi), c(Inf, -Inf))
    expect_equal(openPrimeR:::smallest(c(3, NA, 1)), 1)
    expect_equal(openPrimeR:::largest(c(3, NA, 1)), 3)
})
