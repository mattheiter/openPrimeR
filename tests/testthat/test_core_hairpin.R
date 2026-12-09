# The native hairpins of primers (ticket E4-07).

reference <- function(name) {
    utils::read.csv(test_path("reference", name), stringsAsFactors = FALSE)
}

reference_pcr <- function(dntp = 0) {
    conditions <- reference("v1_thermo_conditions.csv")
    list(Na_concentration = conditions$na, Mg_concentration = conditions$mg,
        K_concentration = conditions$k, Tris_concentration = conditions$tris,
        dNTP_concentration = dntp, primer_concentration = conditions$primer)
}

test_that("hairpin energies differ from the RNA energies of version 1", {
    oligos <- reference("v1_thermo_oligos.csv")
    unambiguous <- !grepl("[^ACGT]", oligos$oligo)
    found <- openPrimeR:::native_hairpins(oligos$oligo, 37, reference_pcr(),
        structures = TRUE)
    expect_false(anyNA(found$deltaG))
    expect_true(all(found$deltaG <= 0))
    difference <- (found$deltaG - oligos$hairpin)[unambiguous]
    # DNA parameters give weaker hairpins than the RNA parameters of v1; the
    # limits are those measured (reference/README.md)
    expect_gt(mean(difference), 1)
    expect_lt(mean(difference), 3.5)
    ours <- found$deltaG[unambiguous]
    theirs <- oligos$hairpin[unambiguous]
    expect_gt(stats::cor(ours, theirs), 0.6)
    # a hairpin has brackets exactly where it has an energy
    expect_equal(grepl("(", found$Structure, fixed = TRUE), found$deltaG < 0)
})

test_that("structures are only reported on request", {
    pcr <- reference_pcr()
    found <- openPrimeR:::native_hairpins("GGGGCCCCAAAAGGGGCCCC", 37, pcr)
    expect_true(is.na(found$Structure))
    found <- openPrimeR:::native_hairpins("GGGGCCCCAAAAGGGGCCCC", 37, pcr, TRUE)
    expect_identical(found$Structure, "((((((((....))))))))")
    expect_lt(found$deltaG, -5)
})

test_that("temperature, empty and unusable primers are handled", {
    pcr <- reference_pcr()
    primers <- c("GGGGCCCCAAAAGGGGCCCC", "", NA, "GGGGCCCCAAAAGGGGCCCC")
    found <- openPrimeR:::native_hairpins(primers, c(37, 37, 37, 60), pcr)
    expect_equal(is.na(found$deltaG), c(FALSE, TRUE, TRUE, FALSE))
    expect_lt(found$deltaG[1], found$deltaG[4])
    expect_error(openPrimeR:::native_hairpins("GGGGXCCCC", 37, pcr),
        "invalid symbol")
})

test_that("primer data frames get the columns of version 1", {
    data(Ippolito)
    primers <- primer.df[1:2, ]
    primers$Forward <- c("GGGGCCCCAAAAGGGGCCCC", "CAGGTGCAGCTGGTGCAG")
    primers$Reverse <- c("", "TTGGTGCCTGGGCTACAA")
    found <- openPrimeR:::compute_secondary_structures(primers, "both", 55,
        reference_pcr(8e-4), structures = TRUE)
    expected <- c("Structure_fw", "Structure_rev", "Structure_deltaG_fw",
        "Structure_deltaG_rev", "Structure_deltaG")
    expect_equal(colnames(found), expected)
    expect_true(is.na(found$Structure_deltaG_rev[1]))
    expect_lt(found$Structure_deltaG[1], -3)
    lower <- pmin(found$Structure_deltaG_fw, found$Structure_deltaG_rev,
        na.rm = TRUE)
    expect_equal(found$Structure_deltaG, lower)
})
