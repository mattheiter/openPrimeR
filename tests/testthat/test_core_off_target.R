testthat::local_edition(3)

# template 1: the forward site at 3 to 12 and the reverse site at 33 to 42 are
# intended; a second forward site at 53 to 62 lies outside the region and faces
# a second reverse site at 73 to 82. Template 2 has a lone forward site.
off_target_templates <- function() {
    forward <- "acgtacgtac"
    reverse <- "ggatccggat" # as it reads on the forward strand
    spacer <- function(n) strrep("t", n)
    data.frame(
        ID = c("a", "b"), Identifier = c(1L, 2L),
        Sequence = c(
            paste0("tt", forward, spacer(20), reverse, spacer(10), forward,
                spacer(10), reverse, "tt"),
            paste0(spacer(30), forward, spacer(44))),
        Allowed_Start_fw = c(1L, 1L), Allowed_End_fw = c(20L, 20L),
        Allowed_Start_rev = c(30L, 60L), Allowed_End_rev = c(45L, 84L),
        stringsAsFactors = FALSE)
}

off_target_primers <- function() {
    data.frame(ID = "pair", Forward = "acgtacgtac", Reverse = "atccggatcc",
        stringsAsFactors = FALSE)
}

test_that("the off-target check lists sites and likely products", {
    found <- openPrimeR:::core_off_targets(off_target_primers(),
        off_target_templates(), allowed.mismatches = 0,
        max.product.length = 100)
    sites <- found$sites
    # acgtacgtac is not its own reverse complement, ggatccggat neither
    expect_identical(sites$template, c(1L, 1L, 1L, 1L, 2L))
    expect_identical(sites$start, c(3L, 33L, 53L, 73L, 31L))
    expect_identical(sites$end, c(12L, 42L, 62L, 82L, 40L))
    expect_identical(sites$direction, c("fw", "rev", "fw", "rev", "fw"))
    expect_identical(sites$strand, c("+", "-", "+", "-", "+"))
    expect_identical(sites$on_target, c(TRUE, TRUE, FALSE, FALSE, FALSE))
    # site 2 is only part of the intended product
    expect_identical(sites$in_product, c(TRUE, FALSE, TRUE, TRUE, FALSE))
    expect_false(any(sites$wrong_length))
    # the intended product of sites 1 and 2 is not listed
    products <- found$products
    expect_identical(found$product_count, 2)
    expect_identical(products$plus_site, c(3L, 1L))
    expect_identical(products$minus_site, c(4L, 4L))
    expect_identical(products$length, c(30L, 80L))
    expect_identical(products$template, c(1L, 1L))
    expect_match(found$scope, "Only the provided templates")
})

test_that("a set with one direction marks sites for wrong product lengths", {
    primers <- off_target_primers()
    primers$Reverse <- ""
    found <- openPrimeR:::core_off_targets(primers, off_target_templates(),
        allowed.mismatches = 0)
    expect_identical(found$sites$start, c(3L, 53L, 31L))
    expect_identical(found$sites$on_target, c(TRUE, FALSE, FALSE))
    expect_identical(found$sites$wrong_length, c(FALSE, TRUE, TRUE))
    expect_identical(found$product_count, 0)
})

test_that("longer products than asked for are not reported", {
    found <- openPrimeR:::core_off_targets(off_target_primers(),
        off_target_templates(), allowed.mismatches = 0,
        max.product.length = 29)
    expect_identical(found$product_count, 0)
    expect_identical(nrow(found$products), 0L)
    expect_false(any(found$sites$in_product))
})

test_that("too many sites are refused", {
    expect_error(
        openPrimeR:::core_off_targets(off_target_primers(),
            off_target_templates(), max.sites = 2),
        "binding sites")
})

test_that("coverage from the sites is that of the search for coverage", {
    data(Ippolito)
    primers <- primer.df
    templates <- template.df
    for (mode in c("within", "any")) {
        found <- openPrimeR:::core_off_targets(primers, templates,
            allowed.mismatches = 5, allowed.region.definition = mode)
        for (k in c(0, 2, 5)) {
            sites <- openPrimeR:::direction_binding_sites(primers, templates,
                "fw", k, mode)
            sites <- sites[sites$in_region, ]
            expected <- matrix(FALSE, nrow(primers), nrow(templates))
            expected[cbind(sites$primer, sites$template)] <- TRUE
            expect_identical(
                openPrimeR:::core_event_coverage(found, k), expected)
        }
    }
})

test_that("sites carry their mismatches", {
    found <- openPrimeR:::core_off_targets(off_target_primers(),
        off_target_templates(), allowed.mismatches = 3)
    sites <- found$sites
    expect_length(found$mismatch_position, sum(sites$mismatches))
    expect_identical(is.na(sites$mismatch_3prime), sites$mismatches == 0L)
    # the position closest to the 3' end is the largest one
    site <- rep(seq_len(nrow(sites)), sites$mismatches)
    last <- vapply(split(found$mismatch_position, site), max, 1L)
    expect_identical(sites$mismatch_3prime[sites$mismatches > 0],
        unname(10L - last + 1L))
    expect_identical(sum(found$counts$count), as.numeric(nrow(sites)))
})

test_that("a pair covers what both of its sequences cover", {
    found <- openPrimeR:::core_off_targets(off_target_primers(),
        off_target_templates(), allowed.mismatches = 0)
    # template 2 has a forward site only
    expect_identical(openPrimeR:::core_event_coverage(found),
        matrix(c(TRUE, FALSE), 1))
})

test_that("criteria on the 3' end are applied to the sites kept", {
    template <- off_target_templates()[1, ]
    primer <- data.frame(ID = "p", Forward = "acgtacgtat", Reverse = "",
        Direction = "fw")
    found <- openPrimeR:::core_off_targets(primer, template,
        allowed.mismatches = 1)
    expect_true(openPrimeR:::core_event_coverage(found)[1, 1])
    strict <- openPrimeR:::core_event_coverage(found, min.mismatch.3prime = 2)
    expect_false(strict[1, 1])
    expect_false(openPrimeR:::core_event_coverage(found, 0)[1, 1])
    expect_error(openPrimeR:::core_event_coverage(found, 2), "Search again")
})

test_that("prepared templates serve several primer sets", {
    templates <- off_target_templates()
    prepared <- openPrimeR:::core_prepare_templates(templates)
    for (i in 1:2) {
        expect_identical(
            openPrimeR:::core_off_targets(off_target_primers(), prepared),
            openPrimeR:::core_off_targets(off_target_primers(), templates))
    }
    file <- tempfile()
    saveRDS(prepared, file)
    loaded <- readRDS(file)
    expect_error(openPrimeR:::core_off_targets(off_target_primers(), loaded),
        "pointer")
})

test_that("too many sites are summarized rather than fail", {
    data(Ippolito)
    primers <- primer.df
    all <- openPrimeR:::core_off_targets(primers, template.df,
        allowed.mismatches = 9)
    limit <- nrow(all$sites) - 1
    some <- openPrimeR:::core_off_targets(primers, template.df,
        allowed.mismatches = 9, max.sites = limit)
    expect_true(some$summarized)
    expect_lt(nrow(some$sites), limit)
    expect_identical(some$counts, all$counts)
    expect_identical(some$product_count, all$product_count)
    expect_identical(openPrimeR:::core_event_coverage(some),
        openPrimeR:::core_event_coverage(all))
    strict <- function() {
        openPrimeR:::core_event_coverage(some, min.mismatch.3prime = 3)
    }
    expect_error(strict(), "summarized")
    whole <- function() {
        openPrimeR:::core_off_targets(primers, template.df,
            allowed.mismatches = 9, max.sites = limit, summarize = FALSE)
    }
    expect_error(whole(), "binding sites")
    tiny <- function() {
        openPrimeR:::core_off_targets(primers, template.df,
            allowed.mismatches = 9, max.sites = 5)
    }
    expect_error(tiny(), "even a summary")
})
