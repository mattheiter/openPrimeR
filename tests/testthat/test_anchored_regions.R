context("Anchored binding regions")

design_settings <- function() {
    file <- system.file("extdata", "settings", "A_Taq_PCR_design.xml",
        package = "openPrimeR")
    suppressMessages(read_settings(file))
}

pol_templates <- function(n = 12) {
    file <- system.file("extdata", "showcase",
        "HIV1_subtype_B_pol_templates.fasta",
        package = "openPrimeR")
    seqs <- Biostrings::readDNAStringSet(file)[seq_len(n)]
    path <- tempfile(fileext = ".fasta")
    Biostrings::writeXStringSet(seqs, path)
    suppressWarnings(suppressMessages(read_templates(path)))
}

test_that("a call without regions anchors both ends of the template", {
    templates <- assign_binding_regions(pol_templates())
    expect_true(all(templates$Anchored_fw))
    expect_true(all(templates$Anchored_rev))
    expect_true(all(templates$Expressed_fw))
    expect_true(all(templates$Allowed_Start_fw == 1L))
    expect_true(all(templates$Allowed_End_rev == templates$Sequence_Length))
    # the region is the reach of the primers, not a choice
    expect_true(all(templates$Allowed_End_fw == 100L))
    # a window stays a window
    window <- assign_binding_regions(pol_templates(), regions = c(1, 40))
    expect_null(window$Anchored_fw)
})

test_that("only the expressed direction named is anchored", {
    templates <- assign_binding_regions(pol_templates(), regions = c(1, 40))
    templates <- assign_binding_regions(templates, expressed.fw = TRUE,
        expressed.rev = FALSE)
    expect_true(all(templates$Anchored_fw))
    expect_null(templates$Anchored_rev)
    behind <- templates$Sequence_Length - templates$Allowed_Start_rev
    expect_true(all(behind == 39L))
})

test_that("the coding start moves the anchor of the forward primers", {
    templates <- assign_binding_regions(pol_templates(), expressed.fw = TRUE,
        coding.start = 7)
    expect_true(all(templates$Allowed_Start_fw == 7L))
    expect_true(all(templates$Coding_Start == 7L))
})

test_that("a stop codon at the end of a template does not hide the frame", {
    templates <- assign_binding_regions(pol_templates())
    coding <- openPrimeR:::template_coding(templates, "fw")
    expect_true(all(coding$source == "detected"))
    expect_true(all(coding$phase == 0L))
})

test_that("anchored candidates start at the anchor and vary in length", {
    templates <- assign_binding_regions(pol_templates())
    for (direction in c("fw", "rev")) {
        found <- openPrimeR:::enumerate_candidates(templates, direction,
            c(18, 24))
        expect_true(all(found$Position == 1L), info = direction)
        expect_setequal(unique(nchar(found$Sequence)), 18:24)
    }
    mixed <- templates
    mixed$Anchored_fw[1] <- FALSE
    expect_error(openPrimeR:::enumerate_candidates(mixed, "fw", c(18, 24)),
        "window")
})

test_that("a site that starts later does not bind in an anchored region", {
    templates <- assign_binding_regions(pol_templates(4))
    settings <- design_settings()
    site <- substr(templates$Sequence[1], 1, 22)
    shifted <- substr(templates$Sequence[1], 3, 24)
    path <- tempfile(fileext = ".fasta")
    writeLines(c(">start_fw", site, ">later_fw", shifted), path)
    primers <- suppressWarnings(suppressMessages(read_primers(path)))
    events <- suppressWarnings(suppressMessages(
        openPrimeR:::find_binding_events(primers, templates[1, ], settings)))
    on_first <- events[events$template == templates$ID[1], ]
    exact <- on_first$primer == primers$ID[1] & on_first$mismatches == 0
    expect_equal(on_first$status[exact], "binds")
    later <- on_first[on_first$primer == primers$ID[2] & on_first$start == 3, ]
    expect_equal(later$status, "off target")
    expect_equal(later$reason, "not at the start of the anchored region")
    # the same primer binds in a window
    window <- assign_binding_regions(pol_templates(4), regions = c(1, 40),
        expressed.fw = FALSE)
    open <- suppressWarnings(suppressMessages(
        openPrimeR:::find_binding_events(primers, window[1, ], settings)))
    at_three <- open$primer == primers$ID[2] & open$start == 3
    open <- open[at_three & open$template == window$ID[1], ]
    expect_equal(open$status, "binds")
})

test_that("a design of an anchored region places every primer at the ends", {
    templates <- assign_binding_regions(pol_templates(20))
    settings <- design_settings()
    conOptions(settings)$amplicon_max <- 4000
    result <- suppressWarnings(suppressMessages(
        design_primers(templates, "both", settings)))
    evaluated <- suppressWarnings(suppressMessages(
        evaluate_set(result$opti, templates, settings)))
    binds <- evaluated$events[evaluated$events$status == "binds", ]
    expect_true(all(binds$start[binds$direction == "fw"] == 1L))
    size <- templates$Sequence_Length[match(
        binds$template[binds$direction == "rev"], templates$ID)]
    expect_true(all(binds$end[binds$direction == "rev"] == size))
    expect_equal(mean(evaluated$templates$covered),
        as.numeric(get_cvg_ratio(result$opti, templates)))
})

test_that("the amplicon limit is hard and the default allows 5000 bp", {
    settings <- design_settings()
    expect_equal(openPrimeR:::design_options(settings)$amplicon,
        c(70L, 5000L))
    expect_equal(openPrimeR:::design_options()$amplicon, c(70L, 5000L))
    templates <- assign_binding_regions(pol_templates(8))
    reach <- openPrimeR:::amplicon_reach(templates, c(70L, 5000L), 20L)
    expect_true(all(reach$reachable))
    # pol is about 3000 bp: a limit of 1000 bp cannot be reached
    short <- openPrimeR:::amplicon_reach(templates, c(70L, 1000L), 20L)
    expect_false(any(short$reachable))
    # with nothing to design for, the call stops and names the reason
    conOptions(settings)$amplicon_max <- 1000
    expect_error(suppressMessages(design_primers(templates, "both", settings)),
        "cannot give an amplicon")
})

test_that("a design counts coverage with the amplicon like the evaluation", {
    settings <- design_settings()
    templates <- assign_binding_regions(pol_templates(8))
    result <- suppressWarnings(suppressMessages(
        design_primers(templates, "both", settings)))
    evaluated <- suppressWarnings(suppressMessages(
        evaluate_set(result$opti, templates, settings)))
    expect_equal(mean(evaluated$templates$covered),
        result$score$components[["coverage"]])
})

test_that("the amplicon limit applies only to sets with both directions", {
    settings <- design_settings()
    conOptions(settings)$amplicon_max <- 100
    templates <- assign_binding_regions(pol_templates(6))
    fw <- suppressWarnings(suppressMessages(
        design_primers(templates, "fw", settings)))
    # a forward set alone has no amplicon, so the short limit does not matter
    expect_equal(fw$score$components[["coverage"]], 1)
    evaluated <- suppressWarnings(suppressMessages(
        evaluate_set(fw$opti, templates, settings)))
    expect_true(all(evaluated$templates$covered))
})

test_that("an empty amplicon_max means no upper limit", {
    settings <- design_settings()
    conOptions(settings)$amplicon_max <- NA_real_
    options <- openPrimeR:::design_options(settings)
    expect_equal(options$amplicon, c(70, Inf))
    # it survives the settings file
    file <- tempfile(fileext = ".xml")
    write_settings(settings, file)
    again <- suppressWarnings(suppressMessages(read_settings(file)))
    expect_equal(openPrimeR:::design_options(again)$amplicon, c(70, Inf))
    expect_match(openPrimeR:::amplicon_text(options$amplicon), "at least 70")
    # a template of any length is reachable, and the design covers it
    templates <- assign_binding_regions(pol_templates(6))
    reach <- openPrimeR:::amplicon_reach(templates, options$amplicon, 20L)
    expect_true(all(reach$reachable))
    result <- suppressWarnings(suppressMessages(
        design_primers(templates, "both", settings)))
    expect_equal(result$score$components[["coverage"]], 1)
})

test_that("the coding end moves the anchor of the reverse primers", {
    utr <- "TAGTGATAATAGCCCCTTTTAAAGGGTAGTAATGA"
    file <- system.file("extdata", "showcase",
        "HIV1_subtype_B_pol_templates.fasta",
        package = "openPrimeR")
    seqs <- Biostrings::readDNAStringSet(file)[1:6]
    ends <- Biostrings::width(seqs)
    longer <- Biostrings::DNAStringSet(paste0(as.character(seqs), utr))
    names(longer) <- names(seqs)
    path <- tempfile(fileext = ".fasta")
    Biostrings::writeXStringSet(longer, path)
    templates <- suppressWarnings(suppressMessages(read_templates(path)))
    anchored <- assign_binding_regions(templates, expressed.rev = TRUE,
        coding.end = ends)
    expect_true(all(anchored$Anchored_rev))
    expect_equal(anchored$Allowed_End_rev, as.integer(ends))
    first <- pmax(1L, anchored$Allowed_End_rev - 99L)
    expect_equal(anchored$Allowed_Start_rev, first)
    expect_equal(anchored$Coding_End, as.integer(ends))
    # without it the primers end at the end of the template
    plain <- assign_binding_regions(templates)
    expect_equal(plain$Allowed_End_rev, templates$Sequence_Length)
    # stop codons in the UTR do not hide the reading frame
    coding <- openPrimeR:::template_coding(anchored, "rev")
    expect_true(all(coding$source == "detected"))
    unaware <- openPrimeR:::template_coding(plain, "rev")
    expect_false(all(unaware$source == "detected"))
    # bad values are named
    expect_error(assign_binding_regions(templates, coding.end = 1e6),
        "coding.end")
    backwards <- function() {
        assign_binding_regions(templates, coding.start = 100, coding.end = 50)
    }
    expect_error(backwards(), "before 'coding.start'")
})

test_that("a design does not count a site that starts later as coverage", {
    file <- system.file("extdata", "showcase",
        "HIV1_subtype_B_pol_templates.fasta",
        package = "openPrimeR")
    seqs <- Biostrings::readDNAStringSet(file)[1:6]
    # three templates start three bases later than the others
    seqs[1:3] <- Biostrings::subseq(seqs[1:3], 4)
    path <- tempfile(fileext = ".fasta")
    Biostrings::writeXStringSet(seqs, path)
    templates <- suppressWarnings(suppressMessages(read_templates(path)))
    templates <- suppressMessages(assign_binding_regions(templates))
    settings <- design_settings()
    result <- suppressWarnings(suppressMessages(design_primers(
        templates, "fw", settings, check = "none")))
    evaluated <- suppressWarnings(suppressMessages(
        evaluate_set(result$opti, templates, settings, check = "none")))
    # the design must have found the evaluation's coverage, not more
    expect_true(all(template_coverage(evaluated)$covered))
})

test_that("area 8: per-template expressed flags anchor only those templates", {
    data(Ippolito, envir = environment())
    templates <- template.df[1:3, ]
    before <- templates$Allowed_End_fw
    made <- suppressWarnings(suppressMessages(assign_binding_regions(
        templates, expressed.fw = c(TRUE, FALSE, FALSE))))
    expect_equal(made$Expressed_fw, c(TRUE, FALSE, FALSE))
    expect_equal(made$Allowed_End_fw[2:3], before[2:3])
    flipped <- suppressWarnings(suppressMessages(assign_binding_regions(
        templates, expressed.fw = c(FALSE, TRUE, TRUE))))
    expect_equal(flipped$Expressed_fw, c(FALSE, TRUE, TRUE))
    expect_true(all(flipped$Anchored_fw[2:3]))
})
