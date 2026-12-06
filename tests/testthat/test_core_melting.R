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
    ours <- found$lowest[unambiguous]
    theirs <- oligos$melting[unambiguous]
    expect_gt(stats::cor(ours, theirs), 0.98)
})

test_that("enthalpy and entropy give the temperature", {
    found <- openPrimeR:::native_melting_temperatures(
        c("GGCCTCTCCACTTAAACCCAGG", "CAGGTGCAGCTGGTGCAG"), reference_pcr())
    expect_false(anyNA(found))
    expect_true(all(found$enthalpy < 0 & found$entropy < 0))
    # the two strands are not in excess, so the concentration is divided by 4
    gas.constant <- 1.9872
    concentration <- reference_pcr()$primer_concentration
    entropy <- found$entropy + gas.constant * log(concentration / 4)
    expect_equal(found$enthalpy / entropy - 273.15, found$lowest,
        tolerance = 0.01)
})

test_that("empty and unusable primers have no temperature", {
    found <- openPrimeR:::native_melting_temperatures(
        c("CAGGTGCAGCTGGTGCAG", "", NA, "NNNNNNGGCCTCTCCACTTAAACC"),
        reference_pcr())
    expect_equal(is.na(found$lowest), c(FALSE, TRUE, TRUE, TRUE))
    pcr <- reference_pcr()
    expect_error(openPrimeR:::native_melting_temperatures("CAGXTG", pcr),
        "invalid symbol")
})

test_that("dNTPs lower the temperature as they bind magnesium", {
    primer <- "CAGGTGCAGCTGGTGCAG"
    melt <- openPrimeR:::native_melting_temperatures
    without <- melt(primer, reference_pcr(0))
    with <- melt(primer, reference_pcr(8e-4))
    expect_lt(with$lowest, without$lowest)
})

test_that("primer data frames get the columns of version 1", {
    forward <- c("CAGGTGCAGCTGGTGCAG", "GGCCTCTCCACTTAAACCCAGG",
        "GGCCTCTCCRCTTAAACCCAGG")
    primers <- data.frame(Forward = forward,
        Reverse = c("", "TTGGTGCCTGGGCTACAA", ""), stringsAsFactors = FALSE)
    pcr <- reference_pcr(8e-4)
    found <- openPrimeR:::compute.melting.temps(primers,
        pcr$primer_concentration, pcr$Na_concentration, pcr$Mg_concentration,
        pcr$K_concentration, pcr$Tris_concentration, "both",
        pcr$dNTP_concentration)
    names <- c("DeltaH", "DeltaS", "Tm_C", "Tm_K")
    expected <- c(paste0(names, "_fw"), paste0(names, "_rev"), "melting_temp",
        "melting_temp_diff")
    expect_equal(colnames(found), expected)
    expect_equal(found$Tm_K_fw, found$Tm_C_fw + 273.15)
    expect_equal(is.na(found$Tm_C_rev), c(TRUE, FALSE, TRUE))
    # the temperature of a primer is the lower of its two directions
    lower <- min(found$Tm_C_fw[2], found$Tm_C_rev[2])
    expect_equal(found$melting_temp[2], lower)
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
