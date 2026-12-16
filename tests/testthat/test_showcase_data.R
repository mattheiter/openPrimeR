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

test_that("the Lassa virus data set is a set of whole segments with regions", {
    data(Lassa_virus, envir = environment())
    expect_true(methods::is(Lassa_virus, "Templates"))
    expect_true(methods::validObject(Lassa_virus))
    expect_equal(nrow(Lassa_virus), 1436)
    expect_equal(as.vector(table(Lassa_virus$Group)[c("L", "S")]),
        c(668L, 768L))
    expect_false(any(duplicated(Lassa_virus$ID)))
    expect_false(any(duplicated(as.character(Lassa_virus$Sequence))))
    # whole segments, one orientation: each is near the length of its RefSeq
    length_of <- nchar(as.character(Lassa_virus$Sequence))
    expect_true(all(length_of[Lassa_virus$Group == "S"] > 0.9 * 3402))
    expect_true(all(length_of[Lassa_virus$Group == "L"] > 0.9 * 7279))
    # one window of 200 bases per direction, inside the template, not expressed
    fw_start <- Lassa_virus$Allowed_Start_fw
    fw_end <- Lassa_virus$Allowed_End_fw
    rev_start <- Lassa_virus$Allowed_Start_rev
    rev_end <- Lassa_virus$Allowed_End_rev
    expect_true(all(fw_end - fw_start < 200))
    expect_true(all(fw_start >= 1 & rev_end <= length_of))
    expect_true(all(fw_end < rev_start))
    expect_false(any(Lassa_virus$Expressed_fw | Lassa_virus$Expressed_rev))
    # the genes of the templates are listed for the same IDs
    file <- system.file("extdata", "showcase", "Lassa_virus_genes.gff3",
        package = "openPrimeR")
    expect_true(nzchar(file))
    genes <- utils::read.table(file, sep = "\t", comment.char = "#",
        quote = "", stringsAsFactors = FALSE)
    expect_true(all(genes$V1 %in% Lassa_virus$ID))
    expect_true(all(genes$V5 > genes$V4))
})

test_that("the OAS IGHV data set has an FR1 region for every template", {
    data(OAS_human_IGHV, envir = environment())
    expect_true(methods::is(OAS_human_IGHV, "Templates"))
    expect_true(methods::validObject(OAS_human_IGHV))
    expect_equal(nrow(OAS_human_IGHV), 19464)
    expect_false(any(duplicated(OAS_human_IGHV$ID)))
    expect_setequal(unique(OAS_human_IGHV$Group),
        c(paste0("IGHV", 1:7), "unassigned"))
    # FR1 is the binding window: from the first base to its end, a limit, not
    # an anchor, and not expressed
    expect_true(all(OAS_human_IGHV$Allowed_Start_fw == 1))
    fr1_end <- OAS_human_IGHV$Allowed_End_fw
    expect_true(all(fr1_end >= 60 & fr1_end <= 90))
    expect_true(all(fr1_end <= OAS_human_IGHV$Sequence_Length))
    expect_false(any(OAS_human_IGHV$Expressed_fw))
    # the end of FR1 is the annotation of the header
    header <- OAS_human_IGHV$Header
    end <- as.integer(sub(".*fr1_end=([0-9]+).*", "\\1", header))
    expect_equal(fr1_end, end)
})

test_that("the OAS IGHV primers cover a sample of the templates", {
    data(OAS_human_IGHV, envir = environment())
    file <- system.file("extdata", "showcase", "OAS_human_IGHV_primers.fasta",
        package = "openPrimeR")
    primers <- suppressWarnings(suppressMessages(read_primers(file)))
    expect_equal(nrow(primers), 49)
    expect_true(all(primers$Direction == "fw"))
    # the reverse primers of the design: the JH primers, as partners
    partner_file <- system.file("extdata", "showcase",
        "OAS_human_IGHV_partners.fasta", package = "openPrimeR")
    partners <- suppressWarnings(suppressMessages(
        read_primers(partner_file, direction = "rev", partner = TRUE)))
    expect_equal(nrow(partners), 3)
    expect_true(all(partners$Partner))
    record <- system.file("extdata", "showcase", "OAS_human_IGHV_design.txt",
        package = "openPrimeR")
    expect_true(file.exists(record))
    # the set covered all 19,464 templates in the design (data-raw/
    # OAS_human_IGHV.R checks it); here, a sample of them
    path <- system.file("extdata", "settings", "A_Taq_PCR_design.xml",
        package = "openPrimeR")
    settings <- suppressMessages(read_settings(path))
    set.seed(1)
    sample <- OAS_human_IGHV[sample(nrow(OAS_human_IGHV), 300), ]
    checked <- suppressWarnings(suppressMessages(
        check_constraints(primers, sample, settings)))
    # the set was designed on all templates with the rule at the annealing
    # temperature, so a sample of them is covered
    expect_equal(set_summary(checked)$coverage, 1)
    # with the partners the coverage is the same and says what it assumes
    both <- suppressWarnings(suppressMessages(
        check_constraints(rbind(primers, partners), sample, settings)))
    expect_equal(set_summary(both)$coverage, 1)
    expect_equal(set_summary(both)$primers, 49)
})
