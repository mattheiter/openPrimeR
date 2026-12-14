context("Penalty score")

design_settings <- function() {
    file <- system.file("extdata", "settings", "A_Taq_PCR_design.xml",
        package = "openPrimeR")
    suppressMessages(read_settings(file))
}

test_that("tolerances come from the limits, with a fallback where equal", {
    r <- penalty_ranges(design_settings())
    gc <- r[r$constraint == "gc_ratio", ]
    expect_equal(c(gc$lower, gc$upper), c(0.4, 0.6))
    expect_equal(c(gc$tolerance_lower, gc$tolerance_upper), c(0.1, 0.1))
    clamp <- r[r$constraint == "gc_clamp", ]
    expect_equal(c(clamp$tolerance_lower, clamp$tolerance_upper), c(1, 1))
    # constraint and limit of the melting temperature are equal
    tm <- r[r$constraint == "melting_temp_range", ]
    expect_equal(c(tm$tolerance_lower, tm$tolerance_upper), c(5, 5))
    dimer <- r[r$constraint == "self_dimerization", ]
    expect_equal(dimer$tolerance_lower, 2)
    expect_true(is.na(dimer$upper))
})

test_that("deviations are 0 inside the range and in tolerance units outside", {
    s <- design_settings()
    inside <- "GCGATCGATCGATCGATCGC"
    d <- primer_deviations(c("AAAAAAAAAAAAAAAAAAAA", inside), s,
        c("gc_ratio", "gc_clamp"), degeneracy = FALSE)
    # 0% GC is 0.4 below the range, with a tolerance of 0.1
    expect_equal(unname(d[1, "gc_ratio"]), 4)
    # no GC at the end is 1 below the clamp range of 1 to 3, tolerance 1
    expect_equal(unname(d[1, "gc_clamp"]), 1)
    expect_equal(unname(d[2, "gc_ratio"]), 0)
})

test_that("the penalty combines the worst and the summed deviation", {
    d <- matrix(c(0, 2, 1, 0, 0, 3), 2, 3, byrow = TRUE)
    expected <- c(0.5 * 2 + 0.5 * 3, 0.5 * 3 + 0.5 * 3)
    expect_equal(penalty_from_deviations(d, 0.5), expected)
    expect_equal(penalty_from_deviations(d, 1), c(2, 3))
    expect_equal(penalty_from_deviations(d, 0), c(3, 3))
    expect_equal(penalty_from_deviations(matrix(0, 2, 0)), c(0, 0))
    expect_error(penalty_from_deviations(d, 2), "alpha")
})

test_that("degeneracy at the end and N are penalized, the rest is free", {
    sequences <- c("ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGR",
        "ACGTACGTACGTACGTAYGT", "RCGTACGTACGTACGTACGT",
        "ACGTNCGTACGTACGTACGT")
    expect_equal(degeneracy_deviation(sequences), c(0, 2, 1, 0, 1))
})

test_that("a degenerate primer is judged on its worst variant", {
    s <- design_settings()
    plain <- "ATGCGATCGATTAGCGATCG"
    degenerate <- "ATGCGATCGATTAGCGATCR"
    expect_gte(sum(primer_deviations(degenerate, s)),
        sum(primer_deviations(plain, s)) - 1e-9)
    expect_equal(unname(primer_deviations(degenerate, s)[1, "degeneracy"]), 2)
})

test_that("score_primers is reproducible and explains itself", {
    use_ippolito()
    primers <- primer.df[1:6, ]
    one <- score_primers(primers, settings)
    two <- score_primers(primers, settings)
    expect_equal(one, two)
    expect_equal(nrow(one), 6)
    expect_true(all(one$Penalty >= 0))
    # the penalty is rebuilt from its breakdown
    others <- setdiff(names(one), c("ID", "Penalty", "Deviation"))
    parts <- as.matrix(one[, others])
    rebuilt <- 0.5 * apply(parts, 1, max) + 0.5 * rowSums(parts)
    expect_equal(one$Penalty, unname(rebuilt))
    expect_equal(one$Deviation, rowSums(parts))
})

test_that("binding quality is bounded, saturating and lower with mismatches", {
    dg <- seq(-5, -30, by = -0.5)
    q <- binding_quality(dg, 0)
    expect_true(all(q >= 0 & q <= 1))
    expect_false(is.unsorted(q))
    expect_equal(binding_quality(c(-11, -13, -15, -40), 0), c(0, 0.5, 1, 1))
    expect_equal(binding_quality(-13, 2), 0.25)
    expect_equal(binding_quality(NA_real_, 0), 0)
    expect_equal(binding_quality(-12, 0, cutoff = -9, saturation = -13), 0.75)
    expect_error(binding_quality(-12, 0, cutoff = -9, saturation = -8))
})

test_that("off-target penalty grows with competition and with templates", {
    # the gap: how much weaker than on target the site binds
    weak <- off_target_penalty(2, 1, 100)
    strong <- off_target_penalty(-1, 1, 100)
    many <- off_target_penalty(-1, 50, 100)
    expect_gt(weak, 0)
    expect_gt(strong, weak)
    expect_gt(many, strong)
    expect_equal(off_target_penalty(1, 0, 100), 1)
    expect_equal(off_target_penalty(c(3, 5, NA, Inf), 3, 100), c(0, 0, 0, 0))
    expect_equal(off_target_penalty(1, 0, 100, margin = 1), 0)
})

test_that("the set score falls with each component and accounts for its loss", {
    full <- score_primer_set(1, rep(0, 4), quality = 1)
    expect_equal(full$score, 100)
    expect_equal(unname(sum(full$lost)), 0)
    worse <- list(
        coverage = score_primer_set(0.9, rep(0, 4), 1),
        penalty = score_primer_set(1, rep(2, 4), 1),
        quality = score_primer_set(1, rep(0, 4), 0.5))
    for (name in names(worse)) {
        x <- worse[[name]]
        expect_lt(x$score, 100)
        expect_equal(unname(sum(x$lost)), 100 - x$score)
        expect_gt(x$lost[[name]], 0)
        others <- setdiff(names(x$lost), name)
        expect_equal(unname(x$lost[others]), rep(0, length(others)))
    }
    # without a quality the term is left out
    expect_equal(score_primer_set(1, rep(0, 4))$score, 100)
    # the number of primers is not part of the score
    expect_equal(score_primer_set(1, rep(0, 40), 1)$score, 100)
    expect_false("size" %in% names(full$components))
})

test_that("the degeneracies of sequences are those of their characters", {
    sequences <- c("ACGT", "", "acgt", "ACRN", "AC-T", "NNNN")
    expect_identical(sequence_degeneracies(sequences),
        score_degen(strsplit(sequences, split = "")))
    expect_identical(sequence_degeneracies(character(0)), NA)
})

test_that("the set penalty does not grow with the size of the set (P01-09)", {
    set.seed(3)
    pool <- runif(500, 0, 3)
    term <- function(n) mean(vapply(1:300, function(i) {
        score_primer_set(1, sample(pool, n))$penalty
    }, numeric(1)))
    small <- term(5)
    large <- term(100)
    # with a maximum the term rises by 0.25 (12%) from 5 to 100 primers
    expect_lt(abs(large - small), 0.12)
    expect_equal(openPrimeR:::size_free_worst(rep(2, 7)), 2)
    expect_equal(openPrimeR:::size_free_worst(c(0, 0, 0, 10), 1),
        unname(quantile(c(0, 0, 0, 10), 0.9, type = 8)))
})
