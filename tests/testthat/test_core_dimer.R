# The native dimers of primers (ticket E4-06).

reference <- function(name) {
    utils::read.csv(test_path("reference", name), stringsAsFactors = FALSE)
}

reference_pcr <- function(dntp = 0) {
    conditions <- reference("v1_thermo_conditions.csv")
    list(Na_concentration = conditions$na, Mg_concentration = conditions$mg,
        K_concentration = conditions$k, Tris_concentration = conditions$tris,
        dNTP_concentration = dntp, primer_concentration = conditions$primer)
}

test_that("self dimers differ from those of version 1 as measured", {
    oligos <- reference("v1_thermo_oligos.csv")
    unambiguous <- !grepl("[^ACGT]", oligos$oligo)
    found <- openPrimeR:::native_dimer_data(oligos$oligo, oligos$oligo,
        reference_pcr(), no.structures = TRUE)
    expect_false(anyNA(found$DeltaG))
    expect_true(all(found$DeltaG <= 0))
    difference <- (found$DeltaG - oligos$self_dimer)[unambiguous]
    # the limits are those measured (reference/README.md), with some room
    expect_lt(abs(mean(difference)), 1)
    expect_lt(stats::median(abs(difference)), 1)
    expect_lt(stats::quantile(abs(difference), 0.95), 3.5)
    expect_gt(stats::cor(found$DeltaG[unambiguous],
            oligos$self_dimer[unambiguous]), 0.88)
})

test_that("cross dimers differ from those of version 1 as measured", {
    dimers <- reference("v1_thermo_dimers.csv")
    unambiguous <- !grepl("[^ACGT]", dimers$first) &
        !grepl("[^ACGT]", dimers$second)
    found <- openPrimeR:::native_dimer_data(dimers$first, dimers$second,
        reference_pcr(), no.structures = TRUE)
    difference <- (found$DeltaG - dimers$cross_dimer)[unambiguous]
    expect_lt(abs(mean(difference)), 0.5)
    expect_lt(stats::median(abs(difference)), 0.5)
    expect_lt(max(abs(difference)), 1.6)
    expect_gt(stats::cor(found$DeltaG[unambiguous],
            dimers$cross_dimer[unambiguous]), 0.94)
    # decisions at the cutoff of -7 kcal/mol
    same <- (found$DeltaG <= -7) == (dimers$cross_dimer <= -7)
    expect_gt(mean(same[unambiguous]), 0.95)
})

test_that("the order of two primers does not matter", {
    dimers <- reference("v1_thermo_dimers.csv")
    pcr <- reference_pcr()
    forward <- openPrimeR:::native_dimer_data(dimers$first, dimers$second,
        pcr, TRUE)
    backward <- openPrimeR:::native_dimer_data(dimers$second, dimers$first,
        pcr, TRUE)
    expect_equal(forward$DeltaG, backward$DeltaG, tolerance = 1e-8)
})

test_that("a structure has three lines with the pairs between", {
    pcr <- reference_pcr()
    found <- openPrimeR:::native_dimer_data("CAGGTGCAGCTGGTGGAGTC",
        "GACTCCACCAGCTGCACCTG", pcr)
    lines <- strsplit(found$Structure, "\n")[[1]]
    expect_length(lines, 3)
    expect_equal(nchar(gsub("[^|]", "", lines[2])), 20)
    without <- openPrimeR:::native_dimer_data("CAGGTGCAGCTGGTGGAGTC",
        "GACTCCACCAGCTGCACCTG", pcr, no.structures = TRUE)
    expect_identical(without$Structure, "")
    expect_equal(without$DeltaG, found$DeltaG)
})

test_that("ambiguous primers count by their most stable variant", {
    pcr <- reference_pcr()
    partner <- "GACTCCACCAGCTGCACCTG"
    with_a <- openPrimeR:::native_dimer_data("CAGGTGCAGCTGGTGGAGTA", partner,
        pcr, TRUE)$DeltaG
    with_g <- openPrimeR:::native_dimer_data("CAGGTGCAGCTGGTGGAGTG", partner,
        pcr, TRUE)$DeltaG
    mixed <- openPrimeR:::native_dimer_data("CAGGTGCAGCTGGTGGAGTR", partner,
        pcr, TRUE)$DeltaG
    expect_equal(mixed, min(with_a, with_g))
})

test_that("pairs without a value give a warning and NA", {
    pcr <- reference_pcr()
    expect_warning(found <- openPrimeR:::native_dimer_data(
        c("CAGGTGCAGCTGGTGGAGTC", strrep("A", 61)),
        c("GACTCCACCAGCTGCACCTG", "AAAA"), pcr, TRUE), "could not be computed")
    expect_equal(is.na(found$DeltaG), c(FALSE, TRUE))
})

test_that("dNTPs weaken dimers as they bind magnesium", {
    first <- "CAGGTGCAGCTGGTGGAGTC"
    second <- "GACTCCACCAGCTGCACCTG"
    without <- openPrimeR:::native_dimer_data(first, second, reference_pcr(0),
        TRUE)
    with <- openPrimeR:::native_dimer_data(first, second, reference_pcr(8e-4),
        TRUE)
    expect_gt(with$DeltaG, without$DeltaG)
})

test_that("the dimers of a set are checked in interactive time", {
    set.seed(3)
    primers <- vapply(seq_len(150), function(i) {
        paste(sample(c("A", "C", "G", "T"), 22, TRUE), collapse = "")
    }, character(1))
    primer.df <- data.frame(Forward = primers, Reverse = "",
        ID = seq_along(primers), stringsAsFactors = FALSE)
    pcr <- reference_pcr(8e-4)
    elapsed <- system.time(found <- openPrimeR:::compute.all.cross.dimers(
        primer.df, pcr$primer_concentration, pcr$Na_concentration,
        pcr$Mg_concentration, pcr$K_concentration, pcr$Tris_concentration,
        no.structures = TRUE, dntp_conc = 8e-4))[["elapsed"]]
    # 150 primers have 11,175 pairs
    expect_lt(elapsed, 30)
    expect_gt(nrow(found), 0)
})
