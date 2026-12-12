
test_that("area 9: ranges cover short regions and keep start and end paired", {
    ranges <- openPrimeR:::create_primer_ranges(10, 18, 1)
    expect_equal(nrow(ranges), 1)
    expect_equal(c(ranges$Start, ranges$End), c(1, 10))
    two <- openPrimeR:::create_primer_ranges(c(30, 30), c(20, 18), c(1, 1))
    expect_true(all(two$End >= two$Start))
    expect_equal(two$End - two$Start + 1 >= 18, rep(TRUE, nrow(two)))
})
