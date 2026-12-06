# The native melting temperatures of primers (ticket E4-04).

reference <- function(name) {
    utils::read.csv(test_path("reference", name), stringsAsFactors = FALSE)
}

reference_pcr <- function(dntp = 0) {
    conditions <- reference("v1_thermo_conditions.csv")
    list(Na_concentration = conditions$na, Mg_concentration = conditions$mg,
        K_concentration = conditions$k, Tris_concentration = conditions$tris,
        dNTP_concentration = dntp, primer_concentration = conditions$primer)
}

test_that("melting temperatures differ from those of version 1 by a shift", {
    oligos <- reference("v1_thermo_oligos.csv")
    unambiguous <- !grepl("[^ACGT]", oligos$oligo)
    found <- openPrimeR:::native_melting_temperatures(oligos$oligo,
        reference_pcr())
    expect_false(anyNA(found$lowest))
    expect_true(all(found$lowest <= found$highest))
    difference <- (found$lowest - oligos$melting)[unambiguous]
    # Primer3 takes the primer concentration for the oligonucleotide, MELTING
    # gave about 6 C less (reference/README.md); the limits are those measured
    expect_gt(mean(difference), 5)
    expect_lt(mean(difference), 7)
    expect_lt(stats::sd(difference), 1.3)
    expect_gt(stats::cor(found$lowest[unambiguous],
        oligos$melting[unambiguous]), 0.98)
})

test_that("enthalpy and entropy give the temperature", {
    found <- openPrimeR:::native_melting_temperatures(
        c("GGCCTCTCCACTTAAACCCAGG", "CAGGTGCAGCTGGTGCAG"), reference_pcr())
    expect_false(anyNA(found))
    expect_true(all(found$enthalpy < 0 & found$entropy < 0))
    # the two strands are not in excess, so the concentration is divided by 4
    gas.constant <- 1.9872
    expect_equal(found$enthalpy / (found$entropy +
        gas.constant * log(reference_pcr()$primer_concentration / 4)) - 273.15,
        found$lowest, tolerance = 0.01)
})

test_that("empty and unusable primers have no temperature", {
    found <- openPrimeR:::native_melting_temperatures(
        c("CAGGTGCAGCTGGTGCAG", "", NA, "NNNNNNGGCCTCTCCACTTAAACC"),
        reference_pcr())
    expect_equal(is.na(found$lowest), c(FALSE, TRUE, TRUE, TRUE))
    expect_error(openPrimeR:::native_melting_temperatures("CAGXTG",
        reference_pcr()), "invalid symbol")
})

test_that("dNTPs lower the temperature as they bind magnesium", {
    primer <- "CAGGTGCAGCTGGTGCAG"
    without <- openPrimeR:::native_melting_temperatures(primer, reference_pcr(0))
    with <- openPrimeR:::native_melting_temperatures(primer, reference_pcr(8e-4))
    expect_lt(with$lowest, without$lowest)
})

test_that("primer data frames get the columns of version 1", {
    primers <- data.frame(Forward = c("CAGGTGCAGCTGGTGCAG", "GGCCTCTCCACTTAAACCCAGG",
        "GGCCTCTCCRCTTAAACCCAGG"), Reverse = c("", "TTGGTGCCTGGGCTACAA", ""),
        stringsAsFactors = FALSE)
    pcr <- reference_pcr(8e-4)
    found <- openPrimeR:::compute.melting.temps(primers,
        pcr$primer_concentration, pcr$Na_concentration, pcr$Mg_concentration,
        pcr$K_concentration, pcr$Tris_concentration, "both",
        pcr$dNTP_concentration)
    expect_equal(colnames(found), c("DeltaH_fw", "DeltaS_fw", "Tm_C_fw",
        "Tm_K_fw", "DeltaH_rev", "DeltaS_rev", "Tm_C_rev", "Tm_K_rev",
        "melting_temp", "melting_temp_diff"))
    expect_equal(found$Tm_K_fw, found$Tm_C_fw + 273.15)
    expect_equal(is.na(found$Tm_C_rev), c(TRUE, FALSE, TRUE))
    # the temperature of a primer is the lower of its two directions
    expect_equal(found$melting_temp[2], min(found$Tm_C_fw[2], found$Tm_C_rev[2]))
    expect_equal(found$melting_temp[1], found$Tm_C_fw[1])
    # the largest difference of any two primers
    all.Tm <- c(found$Tm_C_fw, found$Tm_C_rev[2])
    expect_equal(max(found$melting_temp_diff), max(all.Tm) - min(all.Tm))
    # without primers
    none <- openPrimeR:::compute.melting.temps(primers[0, ],
        pcr$primer_concentration, pcr$Na_concentration, pcr$Mg_concentration,
        pcr$K_concentration, pcr$Tris_concentration, "both")
    expect_equal(nrow(none), 0)
})
