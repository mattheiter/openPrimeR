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

test_that("the VP1 templates are complete and anchor", {
    sets <- c(Coxsackievirus_A10_VP1 = 106, Enterovirus_A71_VP1 = 144)
    for (name in names(sets)) {
        file <- system.file("extdata", "showcase",
            paste0(name, "_templates.fasta"), package = "openPrimeR")
        expect_true(nzchar(file), info = name)
        seqs <- Biostrings::readDNAStringSet(file)
        expect_length(seqs, sets[[name]])
        expect_false(any(duplicated(as.character(seqs))), info = name)
        expect_false(any(duplicated(names(seqs))), info = name)
        width <- Biostrings::width(seqs)
        expect_true(all(width >= 888 & width <= 894 & width %% 3 == 0),
            info = name)
        counts <- Biostrings::alphabetFrequency(seqs, baseOnly = TRUE)
        expect_true(all(counts[, "other"] == 0), info = name)
        # a coding sequence of VP1 without a stop codon
        protein <- as.character(Biostrings::translate(seqs))
        expect_false(any(grepl("*", protein, fixed = TRUE)), info = name)
        templates <- suppressWarnings(suppressMessages(read_templates(file)))
        templates <- assign_binding_regions(templates)
        expect_true(all(templates$Anchored_fw), info = name)
        expect_true(all(templates$Anchored_rev), info = name)
        expect_equal(templates$Allowed_End_rev, templates$Sequence_Length)
    }
})

test_that("a paired design for the enterovirus A71 VP1 covers every template", {
    file <- system.file("extdata", "showcase",
        "Enterovirus_A71_VP1_templates.fasta", package = "openPrimeR")
    templates <- suppressWarnings(suppressMessages(read_templates(file)))
    templates <- assign_binding_regions(templates)
    path <- system.file("extdata", "settings", "A_Taq_PCR_design.xml",
        package = "openPrimeR")
    settings <- suppressMessages(read_settings(path))
    conOptions(settings)$amplicon_max <- 1200
    result <- suppressWarnings(suppressMessages(
        design_primers(templates, "both", settings, check = "none")))
    evaluated <- suppressWarnings(suppressMessages(
        evaluate_set(result$opti, templates, settings, check = "none")))
    covered <- template_coverage(evaluated)
    expect_true(all(covered$covered))
    expect_true(all(covered$amplicon_length <= 1200))
    expect_true(any(result$opti$Forward != ""))
    expect_true(any(result$opti$Reverse != ""))
})
