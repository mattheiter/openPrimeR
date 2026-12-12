context("Shared plot helpers")

test_that("short_ids keeps short ids and shortens long ones", {
    expect_equal(short_ids(c("a", "b")), c("a", "b"))
    long <- strrep("x", 40)
    out <- short_ids(c(long, "y"), max.length = 12)
    expect_true(all(nchar(out) <= 12))
    expect_equal(out[2], "y")
})

test_that("short_ids removes what all ids share", {
    ids <- c("Ippolito2012|VH1|1-18*01", "Ippolito2012|VH1|1-2*02")
    out <- short_ids(ids, max.length = 15)
    expect_false(any(grepl("Ippolito", out)))
    expect_equal(length(unique(out)), 2)
})

test_that("short_ids keeps different ids different", {
    ids <- paste0(strrep("a", 30), c("1", "2", "3"), strrep("b", 30))
    out <- short_ids(ids, max.length = 10)
    expect_equal(length(unique(out)), 3)
    expect_equal(short_ids(c("a", NA, "a")), c("a", NA, "a"))
    expect_equal(short_ids(character(0)), character(0))
})

test_that("the palette and the theme work", {
    expect_equal(length(plot_palette(3)), 3)
    expect_equal(length(plot_palette(12)), 12)
    expect_s3_class(theme_openprimer(), "theme")
})

test_that("constraint_labels names the constraints and keeps unknown ones", {
    out <- constraint_labels(c("gc_ratio", "unknown_one"),
        c("GC ratio", "Unknown"))
    expect_equal(out, c("GC content", "Unknown"))
    expect_equal(constraint_labels(character(0)), character(0))
    expect_false(anyNA(constraint_labels(c("no_runs", "x"))))
})
