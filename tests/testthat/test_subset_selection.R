context("Subset selection")

brute_force <- function(cvg, k) {
    sets <- combn(ncol(cvg), k)
    max(apply(sets, 2, function(s) sum(rowSums(cvg[, s, drop = FALSE]) > 0)))
}

test_that("best_column_subset is optimal on small random instances", {
    set.seed(1)
    for (trial in 1:20) {
        cvg <- matrix(rbinom(14 * 9, 1, 0.25), nrow = 14)
        for (k in 1:5) {
            best <- best_column_subset(cvg, k)
            expect_true(best$exact)
            expect_length(best$index, k)
            expect_equal(best$covered, brute_force(cvg, k))
            expect_equal(sum(rowSums(cvg[, best$index, drop = FALSE]) > 0),
                best$covered)
        }
    }
})

test_that("best_column_subset is reproducible and marks searches that stop", {
    set.seed(2)
    cvg <- matrix(rbinom(60 * 40, 1, 0.1), nrow = 60)
    first <- best_column_subset(cvg, 8)
    expect_identical(first, best_column_subset(cvg, 8))
    limited <- best_column_subset(cvg, 8, max.nodes = 5)
    expect_false(limited$exact)
    expect_length(limited$index, 8)
    expect_gte(first$covered, limited$covered)
    expect_equal(best_column_subset(cvg, 0)$index, integer(0))
    expect_length(best_column_subset(cvg, 100)$index, 40)
})

test_that("smallest_cover and remove.redundant.cols keep the coverage", {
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
        reduced <- remove.redundant.cols(chosen, cvg)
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
