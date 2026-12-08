context("Showcase data")

test_that("the HIV-1 pol templates are complete coding sequences", {
    file <- system.file("extdata", "HIV1", "HIV1_subtype_B_pol_complete.fasta",
        package = "openPrimeR")
    expect_true(nzchar(file))
    seqs <- Biostrings::readDNAStringSet(file)
    expect_length(seqs, 901)
    expect_false(any(duplicated(as.character(seqs))))
    width <- Biostrings::width(seqs)
    expect_true(all(width >= 2990 & width <= 3040))
    expect_true(all(width %% 3 == 0))
    # only A, C, G, T and a stop codon at the end, none inside
    expect_true(all(Biostrings::alphabetFrequency(seqs, baseOnly = TRUE)[,
        "other"] == 0))
    protein <- Biostrings::translate(seqs)
    stops <- Biostrings::vcountPattern("*", protein)
    expect_true(all(stops == 1))
    expect_true(all(substr(as.character(protein), nchar(as.character(protein)),
        nchar(as.character(protein))) == "*"))
    # the binding regions at the two ends are assigned as for a gene to express
    templates <- suppressWarnings(suppressMessages(read_templates(file)))
    templates <- assign_binding_regions(templates, c(1, 40), c(1, 40))
    expect_equal(nrow(templates), 901)
    expect_true(all(templates$Allowed_Start_fw == 1L))
    expect_true(all(templates$Allowed_End_fw == 40L))
    expect_equal(templates$Allowed_End_rev, templates$Sequence_Length)
    expect_equal(templates$Allowed_Start_rev, templates$Sequence_Length - 39L)
})
