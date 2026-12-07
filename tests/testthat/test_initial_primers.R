context("Initial primers")

initial <- function(templates, lengths, direction, ...) {
    args <- list("t", templates, lengths, direction, ...)
    suppressWarnings(do.call(get_initial_primers, args))
}

test_that("windows only (-1) are the candidates of the enumeration", {
    data(Ippolito)
    templates <- template.df[1:30, ]
    primers <- initial(templates, c(18, 20), "fw", cluster.mismatches = -1)
    windows <- enumerate_candidates(templates, "fw", c(18, 20), "within")
    expect_setequal(toupper(primers$Forward), windows$Sequence)
    expect_equal(nrow(primers), nrow(windows))
})

test_that("merged candidates are added, bounded and unambiguous at the end", {
    data(Ippolito)
    templates <- template.df[1:60, ]
    plain <- initial(templates, c(18, 18), "fw", cluster.mismatches = -1)
    merged <- initial(templates, c(18, 18), "fw", max.degen = 8)
    expect_gt(nrow(merged), nrow(plain))
    extra <- setdiff(toupper(merged$Forward), toupper(plain$Forward))
    expect_gt(length(extra), 0)
    expect_true(all(score_degen(strsplit(extra, split = "")) <= 8))
    # plain windows come first and keep their identifiers
    first <- toupper(merged$Forward[seq_len(nrow(plain))])
    expect_equal(first, toupper(plain$Forward))
    # no degeneracy at the last base of a candidate that is not a window
    last <- substring(extra, nchar(extra))
    expect_true(all(last %in% c("A", "C", "G", "T")))
    # a candidate covers its own leader's templates and more, as merged
    expect_true(all(nchar(extra) == 18))
})

test_that("the reverse direction uses the reverse complements", {
    data(Ippolito)
    templates <- template.df[1:20, ]
    templates$Allowed_Start_rev <- nchar(templates$Sequence) - 60
    templates$Allowed_End_rev <- nchar(templates$Sequence) - 10
    rev <- initial(templates, c(18, 18), "rev", cluster.mismatches = -1)
    windows <- enumerate_candidates(templates, "rev", c(18, 18), "within")
    expect_setequal(toupper(rev$Reverse), windows$Sequence)
})

test_that("init.algo tree runs the same workflow with a message", {
    data(Ippolito)
    templates <- template.df[1:15, ]
    naive <- initial(templates, c(18, 19), "fw", init.algo = "naive")
    expect_message(
        tree <- initial(templates, c(18, 19), "fw", init.algo = "tree"),
        "no longer a separate mode")
    expect_equal(tree$Forward, naive$Forward)
})

test_that("the arguments are checked", {
    data(Ippolito)
    templates <- template.df[1:5, ]
    expect_error(initial(templates, c(20, 18), "fw"), "interval")
    expect_error(initial(templates, c(18, 20), "fw", cluster.mismatches = 9),
        "cluster.mismatches")
    expect_error(initial(templates, c(18, 20), "fw", max.degen = 0),
        "strictly positive")
})

test_that("primers are structured by identifier and direction", {
    seqs <- c("ACGTACGTAC", "TTGCATTGCA", "GGGCCCAAAT")
    headers <- c("b|1_fw", "a|1_rev", "b|1_rev")
    df <- openPrimeR:::read_primers.internal(seqs, headers, "_fw", "_rev",
        "none", 16, "s")
    # one row per identifier, in the order of first appearance
    expect_equal(as.character(df$ID), c("b|1", "a|1_rev"))
    expect_equal(df$Forward, c("ACGTACGTAC", ""))
    expect_equal(df$Reverse, c("GGGCCCAAAT", "TTGCATTGCA"))
    expect_equal(as.character(df$Direction), c("both", "rev"))
    read <- openPrimeR:::read_primers.internal
    twice <- c("x_fw", "x_fw")
    expect_error(read(c("ACGT", "ACGA"), twice, "_fw", "_rev", "none", 16, "s"),
        "duplicate directions")
})

test_that("the candidate table is that of the primer import", {
    data(Ippolito)
    sub <- template.df[1:15, ]
    for (direction in c("fw", "rev")) {
        set <- openPrimeR:::create.initial.primer.set(sub, 18:20, direction,
            "run", "within", "naive", 16, 1)
        expect_gt(length(set), 0)
        expect_false(anyDuplicated(names(set)) > 0)
        direct <- openPrimeR:::candidate_table(set, direction, "run")
        parsed <- openPrimeR:::read_primers.internal(set, names(set), "fw",
            "rev", merge.ambig = "none", 16, "run")
        expect_identical(direct, parsed)
    }
})

test_that("candidates at one place are numbered in their order", {
    number <- openPrimeR:::occurrence_number
    got <- number(c(1, 2, 1, 1, 2), c(5, 5, 5, 6, 5), rep(9, 5))
    expect_identical(got, c(1L, 1L, 2L, 1L, 2L))
    expect_identical(number(integer(0), integer(0), integer(0)), integer(0))
    set.seed(3)
    a <- sample(3, 200, replace = TRUE)
    b <- sample(3, 200, replace = TRUE)
    c <- sample(3, 200, replace = TRUE)
    key <- paste(a, b, c)
    expect_identical(number(a, b, c),
        stats::ave(seq_along(key), key, FUN = seq_along))
})

test_that("template tags are those of uniqtag", {
    xs <- c("IGHV1-2*01", "IGHV1-2*02", "IGHV3-23", "IGHV3-23", "ab", "A b_c",
        "IGKV1")
    for (k in c(1, 3, 5)) {
        expect_identical(openPrimeR:::unique_tags(xs, k),
            uniqtag::uniqtag(xs, k))
    }
    expect_identical(openPrimeR:::unique_tags(unique(xs), 5),
        uniqtag::uniqtag(unique(xs), 5))
})

test_that("reverse candidates are windows of the reverse complement", {
    data(Ippolito)
    templates <- template.df[1:3, ]
    candidates <- openPrimeR:::get_initial_primers("s", templates, c(18, 18),
        "rev", "within", "naive", 1, cluster.mismatches = -1)
    flipped <- openPrimeR:::rev.comp.sequence(templates$Sequence)
    found <- vapply(as.character(candidates$Reverse), function(x) {
        any(grepl(x, flipped, fixed = TRUE))
    }, logical(1))
    expect_gt(length(found), 0)
    expect_true(all(found))
})
