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
        max.product.length = 100, max.free.energy = NA)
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
        allowed.mismatches = 0, max.free.energy = NA)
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

test_that("the limit of sites grows with the search, up to a bound", {
    limit <- openPrimeR:::off_target_site_limit
    expect_equal(limit(43, 1000), 1e6)
    expect_equal(limit(300, 19464), 2 * 300 * 19464)
    expect_true(limit(300, 19464) > 1e6)
    expect_equal(limit(1e4, 1e5), 2.5e7)
})

test_that("coverage from the sites is that of the search for coverage", {
    use_ippolito()
    template.df <- leader_templates(template.df)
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
    use_ippolito()
    template.df <- leader_templates(template.df)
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

# an intended site, a site with six mismatches at the 5' end, one with a
# mismatch at the 3' terminal base and one on the other strand
energy_case <- function() {
    primer <- "gcagctggtgcagtctggag"
    five <- paste0("cgtcga", substring(primer, 7))
    terminal <- paste0(substr(primer, 1, 19), "c")
    spacer <- strrep("t", 30)
    other <- as.character(Biostrings::reverseComplement(
        Biostrings::DNAString(primer)))
    sequence <- paste0("tttt", primer, spacer, five, spacer, terminal, spacer,
        tolower(other), "tttt")
    list(templates = data.frame(ID = "a", Identifier = 1L, Sequence = sequence,
            Allowed_Start_fw = 1L, Allowed_End_fw = 30L,
            Allowed_Start_rev = 1L, Allowed_End_rev = 30L,
            stringsAsFactors = FALSE),
        primers = data.frame(ID = "p", Forward = primer, Reverse = "",
            stringsAsFactors = FALSE),
        sites = c(primer, five, terminal, primer))
}

test_that("sites bind by their free energy", {
    case <- energy_case()
    found <- openPrimeR:::core_off_targets(case$primers, case$templates)
    sites <- found$sites
    expect_identical(sites$start, c(5L, 55L, 105L, 155L))
    expect_identical(sites$strand, c("+", "+", "+", "-"))
    expect_identical(sites$mismatches, c(0L, 6L, 1L, 0L))
    energy <- openPrimeR:::native_duplex_energies(
        rep(case$primers$Forward, 3), case$sites[c(1, 2, 4)], list(
            K_concentration = 0.05, Mg_concentration = 0.0015,
            primer_concentration = 2e-7, template_concentration = 1.28e-11))
    expect_equal(sites$free_energy[c(1, 2, 4)], energy)
    # a mismatch at the 3' terminal base: no candidate
    expect_identical(is.na(sites$free_energy), c(FALSE, FALSE, TRUE, FALSE))
    expect_identical(sites$binds, c(TRUE, TRUE, FALSE, TRUE))
    expect_identical(sites$wrong_length, c(FALSE, TRUE, FALSE, FALSE))
    expect_equal(sites$free_energy_difference,
        sites$free_energy - sites$free_energy[1])
    # the products with the other strand, ranked by the weaker site
    expect_identical(found$products$plus_site, c(1L, 2L))
    expect_equal(found$products$free_energy, sites$free_energy[c(4, 2)])
})

test_that("the cutoff, the 3' stretch and the conditions can be set", {
    case <- energy_case()
    check <- function(...) {
        openPrimeR:::core_off_targets(case$primers, case$templates, ...)
    }
    default <- check()
    middle <- mean(default$sites$free_energy[1:2])
    strict <- check(max.free.energy = middle)
    expect_identical(strict$sites$binds, c(TRUE, FALSE, FALSE, TRUE))
    expect_identical(strict$products$plus_site, 1L)
    expect_identical(check(stretch.3prime = 0)$sites$start,
        c(5L, 105L, 155L))
    # the second site matches in its last 14 positions
    expect_identical(check(stretch.3prime = 14)$sites$start,
        c(5L, 55L, 105L, 155L))
    expect_identical(check(stretch.3prime = 15)$sites$start,
        c(5L, 105L, 155L))
    mismatches <- check(max.free.energy = NA, allowed.mismatches = 6)
    expect_true(all(is.na(mismatches$sites$free_energy)))
    expect_identical(mismatches$sites$binds,
        mismatches$sites$mismatches <= 3)
    conditions <- list(K_concentration = 1, primer_concentration = 2e-7,
        template_concentration = 1e-11)
    salt <- check(pcr = conditions)
    expect_lt(salt$sites$free_energy[1], default$sites$free_energy[1])
})
