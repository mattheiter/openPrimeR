context("Greedy selection")

random_cover <- function(candidates, templates, density, seed) {
    set.seed(seed)
    covered <- lapply(seq_len(candidates), function(i) {
        which(stats::runif(templates) < density)
    })
    list(covered = covered, templates = templates)
}

test_that("the greedy cover is complete on what can be covered", {
    x <- random_cover(60, 80, 0.1, 1)
    found <- greedy_select_primers(x$covered, x$templates)
    reachable <- length(unique(unlist(x$covered)))
    expect_equal(found$coverable, reachable)
    expect_equal(sum(found$covered), reachable)
    expect_equal(sum(found$new_templates), reachable)
    expect_equal(found$stop, "complete")
    expect_true(all(found$new_templates > 0))
    expect_false(anyDuplicated(found$primer) > 0)
    expect_equal(length(found$uncovered), x$templates - reachable)
})

test_that("a penalty with lambda prefers a clean primer of equal coverage", {
    covered <- list(1:4, 1:4)
    found <- greedy_select_primers(covered, 4, penalty = c(3, 0), lambda = 0.5)
    expect_equal(found$primer, 2)
    plain <- greedy_select_primers(covered, 4, penalty = c(3, 0), lambda = 0)
    expect_equal(plain$primer, 1)
})

test_that("a lower penalty can lose to much more coverage", {
    covered <- list(1:10, 1:2)
    found <- greedy_select_primers(covered, 10, penalty = c(2, 0), lambda = 0.1)
    expect_equal(found$primer[1], 1)
})

test_that("rejected candidates are never picked", {
    x <- random_cover(40, 50, 0.15, 2)
    allowed <- rep(c(TRUE, FALSE), 20)
    found <- greedy_select_primers(x$covered, x$templates, allowed = allowed)
    expect_true(all(allowed[found$primer]))
})

test_that("lazy and exhaustive evaluation pick the same primers", {
    x <- random_cover(80, 90, 0.08, 3)
    set.seed(4)
    quality <- lapply(x$covered, function(i) stats::runif(length(i)))
    penalty <- stats::runif(80, 0, 3)
    args <- list(x$covered, x$templates, penalty = penalty, lambda = 0.3,
        quality = quality, beta = 0.2)
    lazy <- do.call(greedy_select_primers, args)
    all <- do.call(greedy_select_primers, c(args, list(exhaustive = TRUE)))
    expect_equal(lazy$primer, all$primer)
    expect_lte(lazy$evaluations, all$evaluations)
})

test_that("a better binder breaks a tie with a quality weight", {
    covered <- list(1:3, 1:3)
    quality <- list(c(0.2, 0.2, 0.2), c(0.9, 0.9, 0.9))
    expect_equal(greedy_select_primers(covered, 3)$primer, 1)
    found <- greedy_select_primers(covered, 3, quality = quality, beta = 0.1)
    expect_equal(found$primer, 2)
})

test_that("target, limit and bad input are handled", {
    x <- random_cover(50, 60, 0.1, 5)
    half <- greedy_select_primers(x$covered, x$templates, required = 0.5)
    expect_equal(half$stop, "target")
    expect_gte(sum(half$covered), 30)
    two <- greedy_select_primers(x$covered, x$templates, max.primers = 2)
    expect_equal(length(two$primer), 2)
    expect_equal(two$stop, "max_primers")
    expect_error(greedy_select_primers(list(1), 1, beta = 0.1),
        "quality")
    expect_error(greedy_select_primers(list(5), 3), "not exist")
})
