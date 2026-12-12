context("Region ranking")

# templates of 160 bases: a variable stretch, then a conserved site at
# positions 60 to 90 (a little different in some), then a variable stretch
site_templates <- function(n = 40) {
    set.seed(5)
    random <- function(k) {
        paste(sample(c("A", "C", "G", "T"), k, TRUE), collapse = "")
    }
    site <- "ACGTTGCAAGCTTCGGATCCAGGTCAAGTC"
    sequences <- vapply(seq_len(n), function(i) {
        own <- site
        if (i %% 4 == 0) {
            substr(own, 5, 5) <- "A"
        }
        paste0(random(59), own, random(160 - 59 - nchar(site)))
    }, "")
    env <- new.env()
    data(Ippolito, envir = env)
    templates <- env$template.df[seq_len(n), ]
    templates$Sequence <- sequences
    templates$InputSequence <- sequences
    templates$Allowed_Start_fw <- 1L
    templates$Allowed_End_fw <- 40L
    templates$Allowed_Start_rev <- 120L
    templates$Allowed_End_rev <- 160L
    templates
}

test_that("a conserved site outside the region is found by a shift", {
    templates <- site_templates()
    ranking <- suggest_binding_regions(templates, "fw", win.len = 20,
        width = 40, mismatches = 1, extend = 40, step = 10)
    expect_s3_class(ranking, "data.frame")
    expect_equal(ranking$rank, seq_len(nrow(ranking)))
    # the region as given does not hold the site: it takes a primer for
    # every template, and ten primers reach a quarter of them
    current <- ranking[attr(ranking, "current"), ]
    expect_true(current$current)
    expect_equal(current$primers, nrow(templates))
    expect_equal(current$coverage, 10 / nrow(templates))
    # the best shift holds the site: one primer with a mismatch covers all
    best <- ranking[1, ]
    expect_equal(best$primers, 1)
    expect_equal(best$coverage, 1)
    expect_equal(best$covered, 1)
    expect_gte(best$start, 20)
    expect_lte(best$start, 50)
    expect_gte(best$primers, best$lower_bound)
    # intervals outside every template come last
    expect_true(all(diff(ranking$primers == 0) >= 0))
    # without the mismatch, the changed templates need a second primer
    strict <- suggest_binding_regions(templates, "fw", win.len = 20,
        width = 40, mismatches = 0, extend = 40, step = 10)
    expect_equal(strict[1, "primers"], 2)
})

test_that("the reverse direction works on the reverse complements", {
    templates <- site_templates(20)
    reverse <- core_reverse_complement(templates$Sequence)
    templates$Sequence <- reverse
    templates$InputSequence <- reverse
    ranking <- suggest_binding_regions(templates, "rev", win.len = 20,
        width = 40, mismatches = 1, extend = 40, step = 10)
    expect_equal(nrow(ranking), 9)
    expect_true(all(ranking$coverage >= 0 & ranking$coverage <= 1))
})

test_that("a greedy cover is correct on a small case", {
    # primer 1 covers templates 1-3, primer 2 covers 3-4, primer 3 covers 4
    found <- greedy_cover_size(c(1, 1, 1, 2, 2, 3), c(1, 2, 3, 3, 4, 4))
    expect_equal(found$covered, 4L)
    expect_equal(found$primers, 2L)
    expect_equal(found$largest, 3L)
    empty <- greedy_cover_size(integer(0), integer(0))
    expect_equal(empty$primers, 0L)
})

test_that("bad arguments are reported", {
    templates <- site_templates(5)
    narrow <- function() suggest_binding_regions(templates, "fw", width = 10)
    expect_error(narrow(), "smaller than the primer length")
    expect_error(suggest_binding_regions(data.frame(a = 1), "fw"),
        "valid template")
})

test_that("intervals that reach more templates rank before smaller sets", {
    templates <- site_templates(20)
    ranking <- suggest_binding_regions(templates, "fw", win.len = 20,
        width = 40, mismatches = 1, extend = 40, step = 10)
    ok <- ranking$primers > 0
    expect_true(all(diff(ranking$covered[ok]) <= 1e-12))
})
