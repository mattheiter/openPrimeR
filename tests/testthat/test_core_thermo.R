# The native free energies of primers on binding sites (ticket E4-05).

data(Ippolito)

reference <- function(name) {
    utils::read.csv(test_path("reference", name), stringsAsFactors = FALSE)
}

test_that("free energies agree with those of version 1", {
    duplexes <- reference("v1_thermo_duplexes.csv")
    # v1 gave the strand the primer anneals to; the primer reads its complement
    sites <- as.character(Biostrings::reverseComplement(
        Biostrings::DNAStringSet(duplexes$strand)))
    conditions <- reference("v1_thermo_conditions.csv")
    pcr <- list(Na_concentration = conditions$na,
        Mg_concentration = conditions$mg, K_concentration = conditions$k,
        Tris_concentration = conditions$tris, dNTP_concentration = 0,
        primer_concentration = conditions$primer,
        template_concentration = conditions$template)
    found <- openPrimeR:::native_duplex_energies(duplexes$primer, sites, pcr)
    expect_false(anyNA(found))
    difference <- abs(found - duplexes$free_energy)
    # the limits are those measured, with some room (reference/README.md)
    exact <- duplexes$mismatches == 0
    expect_lt(max(difference[exact]), 0.7)
    expect_lt(stats::median(difference), 0.5)
    expect_lt(stats::quantile(difference, 0.95), 1.2)
    expect_lt(max(difference), 3)
    expect_gt(stats::cor(found, duplexes$free_energy), 0.99)
    # decisions at the cutoff of -9 kcal/mol
    same <- (found <= -9) == (duplexes$free_energy <= -9)
    expect_true(all(same[duplexes$mismatches <= 1]))
    expect_gt(mean(same), 0.97)
})

test_that("forward and reverse sites give the same energies", {
    pcr <- PCR(settings)
    primer <- "CAGGTGCAGCTGGTGCAG"
    template.df <- data.frame(
        Sequence = c(paste0("TTTT", primer, "TTTT"),
            paste0("TTTT", as.character(Biostrings::reverseComplement(
                Biostrings::DNAString(primer))), "TTTT")),
        stringsAsFactors = FALSE)
    template.df$Identifier <- 1:2
    primer.df <- data.frame(Identifier = c("a", "b"),
        Direction = c("fw", "rev"), Forward = c(tolower(primer), ""),
        Reverse = c("", primer), Covered_Seqs = c("1", "2"),
        Binding_Position_Start_fw = c("5", ""),
        Binding_Position_End_fw = c("22", ""),
        Binding_Position_Start_rev = c("", "5"),
        Binding_Position_End_rev = c("", "22"), stringsAsFactors = FALSE)
    energies <- openPrimeR:::get.duplex.energies(primer.df, template.df,
        settings, "on_target")
    expected <- openPrimeR:::native_duplex_energies(primer, primer, pcr)
    expect_equal(energies, list(expected, expected))
    expect_lt(expected, -15)
})

test_that("events without a free energy are reported", {
    long <- strrep("ACGTTGCA", 8)
    template.df <- data.frame(Sequence = long, Identifier = 1,
        stringsAsFactors = FALSE)
    primer.df <- data.frame(Identifier = "p", Direction = "fw",
        Forward = long, Reverse = "", Covered_Seqs = "1",
        Binding_Position_Start_fw = "1", Binding_Position_End_fw = "64",
        Binding_Position_Start_rev = "", Binding_Position_End_rev = "",
        stringsAsFactors = FALSE)
    expect_warning(
        energies <- openPrimeR:::get.duplex.energies(primer.df, template.df,
            settings, "on_target"),
        "1 binding events have no free energy")
    expect_equal(energies, list(NA_real_))
})
