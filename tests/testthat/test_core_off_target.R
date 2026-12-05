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
