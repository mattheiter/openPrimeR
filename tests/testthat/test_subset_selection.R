context("Subset selection")

brute_force <- function(cvg, k) {
    sets <- combn(ncol(cvg), k)
    max(apply(sets, 2, function(s) sum(rowSums(cvg[, s, drop = FALSE]) > 0)))
}

test_that("best_column_subsets is optimal on small random instances", {
    set.seed(1)
    for (trial in 1:20) {
        cvg <- matrix(rbinom(14 * 9, 1, 0.25), nrow = 14)
        found <- best_column_subsets(cvg)
        expect_equal(found$size, 1:9)
        for (k in 1:5) {
            expect_true(found$exact[k])
            expect_length(found$index[[k]], k)
            expect_equal(found$covered[k], brute_force(cvg, k))
            chosen <- cvg[, found$index[[k]], drop = FALSE]
            expect_equal(sum(rowSums(chosen) > 0), found$covered[k])
        }
    }
})

test_that("best_column_subsets is reproducible and marks searches that stop", {
    set.seed(2)
    cvg <- matrix(rbinom(60 * 40, 1, 0.1), nrow = 60)
    first <- best_column_subsets(cvg)
    expect_identical(first, best_column_subsets(cvg))
    expect_false(any(first$exact))
    expect_equal(nrow(first), 40)
    expect_true(all(diff(first$covered) >= 0))
    small <- best_column_subsets(cvg[, 1:12])
    expect_true(all(small$exact))
    expect_equal(nrow(best_column_subsets(cvg[, 0])), 0)
})

test_that("smallest_cover and remove_redundant_cols keep the coverage", {
    set.seed(3)
    for (trial in 1:20) {
        cvg <- matrix(rbinom(25 * 12, 1, 0.2), nrow = 25)
        target <- rowSums(cvg) > 0
        keep <- smallest_cover(cvg)
        expect_true(all((rowSums(cvg[, keep, drop = FALSE]) > 0)[target]))
        # no column of the result can be left out
        for (column in keep) {
            rest <- setdiff(keep, column)
            if (length(rest) > 0) {
                still <- rowSums(cvg[, rest, drop = FALSE]) > 0
                expect_false(all(still[target]))
            }
        }
        chosen <- sort(sample(ncol(cvg), 8))
        reduced <- remove_redundant_cols(chosen, cvg)
        expect_true(all(reduced %in% chosen))
        before <- rowSums(cvg[, chosen, drop = FALSE]) > 0
        after <- rowSums(cvg[, reduced, drop = FALSE]) > 0
        expect_identical(before, after)
        expect_lte(length(reduced), length(chosen))
    }
})

test_that("subset_primer_set returns the subsets by size without an ILP", {
    data(Ippolito)
    primers <- primer.df
    subsets <- subset_primer_set(primers, template.df, k = 2)
    sizes <- vapply(subsets, nrow, integer(1))
    expect_equal(sizes, seq(2, by = 2, length.out = length(subsets)))
    coverage <- vapply(subsets, function(x) {
        as.numeric(get_cvg_ratio(x, template.df))
    }, numeric(1))
    expect_false(is.unsorted(coverage))
    is_exact <- vapply(subsets, function(x) isTRUE(attr(x, "exact")),
        logical(1))
    expect_true(all(is_exact))
    expect_false("lpSolveAPI" %in% loadedNamespaces())
})

test_that("area 9: subsets are written when only a folder is given", {
    data(Ippolito)
    folder <- tempfile("subsets")
    primers <- suppressWarnings(suppressMessages(
        check_constraints(primer.df, template.df, settings)))
    run <- function() {
        subset_primer_set(primers, template.df, k = 4,
            cur.results.loc = folder)
    }
    subsets <- suppressMessages(run())
    expect_true(dir.exists(folder))
    expect_gt(length(list.files(folder)), 0)
})

test_that("the search for the best subsets stops at the timeout", {
    set.seed(3)
    cvg <- matrix(rbinom(4000 * 22, 1, 0.3), 4000, 22)
    expect_error(best_column_subsets(cvg, exact.limit = 22L, timeout = 1e-6),
        "time", ignore.case = TRUE)
    # without a timeout the same call finishes
    expect_equal(nrow(best_column_subsets(cvg[, 1:8], exact.limit = 8L)), 8L)
})
