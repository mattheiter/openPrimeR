context("Showcase data")

test_that("the HIV-1 pol templates are complete coding sequences", {
    file <- system.file("extdata", "showcase",
        "HIV1_subtype_B_pol_templates.fasta",
        package = "openPrimeR")
    expect_true(nzchar(file))
    seqs <- Biostrings::readDNAStringSet(file)
    expect_length(seqs, 901)
    expect_false(any(duplicated(as.character(seqs))))
    width <- Biostrings::width(seqs)
    expect_true(all(width >= 2990 & width <= 3040))
    expect_true(all(width %% 3 == 0))
    # only A, C, G, T and a stop codon at the end, none inside
    counts <- Biostrings::alphabetFrequency(seqs, baseOnly = TRUE)
    expect_true(all(counts[, "other"] == 0))
    protein <- as.character(Biostrings::translate(seqs))
    found <- gregexpr("*", protein, fixed = TRUE)
    expect_true(all(lengths(found) == 1))
    expect_true(all(endsWith(protein, "*")))
    # the binding regions at the two ends are assigned as for a gene to express
    templates <- suppressWarnings(suppressMessages(read_templates(file)))
    templates <- assign_binding_regions(templates, regions = c(1, 40))
    expect_equal(nrow(templates), 901)
    expect_true(all(templates$Allowed_Start_fw == 1L))
    expect_true(all(templates$Allowed_End_fw == 40L))
    expect_equal(templates$Allowed_End_rev, templates$Sequence_Length)
    expect_equal(templates$Allowed_Start_rev, templates$Sequence_Length - 39L)
})

test_that("the coxsackievirus A10 VP1 templates are complete and anchor", {
    file <- system.file("extdata", "showcase",
        "Coxsackievirus_A10_VP1_templates.fasta", package = "openPrimeR")
    expect_true(nzchar(file))
    seqs <- Biostrings::readDNAStringSet(file)
    expect_length(seqs, 106)
    expect_false(any(duplicated(as.character(seqs))))
    expect_false(any(duplicated(names(seqs))))
    expect_true(all(Biostrings::width(seqs) == 894))
    counts <- Biostrings::alphabetFrequency(seqs, baseOnly = TRUE)
    expect_true(all(counts[, "other"] == 0))
    # a coding sequence of VP1 without a stop codon
    protein <- as.character(Biostrings::translate(seqs))
    expect_false(any(grepl("*", protein, fixed = TRUE)))
    templates <- suppressWarnings(suppressMessages(read_templates(file)))
    templates <- assign_binding_regions(templates)
    expect_true(all(templates$Anchored_fw))
    expect_true(all(templates$Anchored_rev))
    expect_equal(templates$Allowed_End_rev, templates$Sequence_Length)
})
