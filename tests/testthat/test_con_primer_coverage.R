context("Primer coverage")

test_that("mismatches count only if they change no amino acid", {
    data(Ippolito)
    template.df <- template.df[1:3, ]
    # reading frame: aga|tac|..., and the third template has a stop codon taa
    template.df$InputSequence <- c("agatacacccccccccccccc",
                                   "agatacagattacagattaca",
                                   "agataaagattacagattaca")
    template.df <- assign_binding_regions(template.df, fw = c(1, 14),
        rev = c(1, 5))
    # gataga and gataaa differ from gatac in the codon tac and make it a stop;
    # gatgaa turns the stop taa into tga
    seqs <- c("gataga", "gataaa", "gatgaa")
    fname <- tempfile("test.fasta")
    seqinr::write.fasta(as.list(seqs),
        as.list(paste0("testPrimer", 1:3, "_fw")), fname)
    primer.df <- read_primers(fname)
    conOptions(settings)$allowed_mismatches <- 1
    cvg_constraints(settings) <- list()
    coverage <- function(templates) {
        check_constraints(primer.df, templates, settings,
            active.constraints = "primer_coverage")$primer_coverage
    }
    anything <- assign_binding_regions(template.df, expressed.fw = FALSE)
    expect_equal(coverage(anything), c(3, 3, 1))
    translated <- assign_binding_regions(template.df, reading.frame = 0)
    expect_equal(coverage(translated), c(1, 1, 1))
    # translated from the second codon of the primers' site on, nothing before
    # it matters, but all mismatches lie behind it
    late <- assign_binding_regions(template.df, coding.start = 4)
    expect_equal(coverage(late), c(1, 1, 1))
    beyond <- assign_binding_regions(template.df, coding.start = 10)
    expect_equal(coverage(beyond), c(3, 3, 1))
    # the frames of these short templates cannot be told
    expect_warning(unknown <- coverage(template.df), "reading frame is unknown")
    expect_true(all(unknown <= coverage(translated)))
    # the settings of version 1 no longer decide
    cvg_constraints(settings) <- list("stop_codon" = c(min = 0, max = 0))
    expect_equal(coverage(anything), c(3, 3, 1))
})

test_that("coding arguments are checked and reported", {
    data(Ippolito)
    templates <- template.df[1:3, ]
    n <- nchar(templates$Sequence)
    expect_error(assign_binding_regions(templates, reading.frame = 3), "0, 1")
    expect_error(assign_binding_regions(templates, coding.start = n[1] + 1),
        "position")
    expect_error(assign_binding_regions(templates, expressed.fw = NA), "TRUE")
    expect_error(assign_binding_regions(templates, expressed.rev = c(TRUE,
        FALSE)), "one value")
    expect_error(assign_binding_regions(templates, reading.frame = 1,
        coding.start = 1), "disagree")
    set <- assign_binding_regions(templates, fw = c(1, 30),
        coding.start = c(1, 5, NA), reading.frame = c(NA, NA, 2),
        expressed.rev = FALSE)
    coding <- openPrimeR:::template_coding(set, "fw")
    expect_equal(coding$source, c("coding start", "coding start",
        "reading frame"))
    expect_equal(coding$begin, c(0L, 4L, 0L))
    expect_equal(coding$phase, c(0L, 1L, 2L))
    expect_equal(openPrimeR:::template_coding(set, "rev")$state, rep(0L, 3))
})

test_that("frames are detected where only one has no stop codon", {
    sequences <- c("GCTAAGCTAGGC", "ATGTGACC", "TAACTAGCTGAC")
    expect_equal(openPrimeR:::rcpp_reading_frames(sequences, 2L),
        c(0L, NA, NA))
    # the templates for which version 1 chose a frame by similarity
    fasta <- system.file("extdata", "IMGT_data", "templates",
        "Homo_sapiens_IGH_functional_exon.fasta", package = "openPrimeR")
    templates <- read_templates(fasta)
    ambiguous <- templates[grepl("IGHV3-11\\*02", templates$ID), ]
    expect_gt(nrow(ambiguous), 0)
    expect_true(all(openPrimeR:::template_coding(ambiguous)$source ==
        "unknown"))
})

test_that("Free energy filter", {
    # check whether binding events are filtered correctly according to their free energies
    if (!check.tool.function()["OligoArrayAux"]) {
        # cannot test without OligoArrayAux
        skip("OligoArrayAux not available.")
    }
    data(Ippolito)
    primer.df <- primer.df[1:2,]
    # get baseline results if we don't filter
    cvg_constraints(settings) <- list("annealing_DeltaG" = c("max" = 0)) # no filtering
    constraint.df <- check_constraints(primer.df, template.df, settings,
                        active.constraints = "primer_coverage")
    # decide for a cutoff:
    deltaG.cutoff <- -15 # everything greater than -15 should be filtered
    # retrieve observed values
    deltaG.values <- lapply(strsplit(constraint.df$annealing_DeltaG, split = ","), as.numeric)
    sel.idx <- lapply(deltaG.values, function(x) which(x <= deltaG.cutoff))
    filtered.cvd.seqs <- sapply(seq_along(sel.idx), function(x) paste0(strsplit(constraint.df$Covered_Seqs[x], split = ",")[[1]][sel.idx[[x]]], collapse = ","))
    filtered.cvg <- sapply(sel.idx, length)
    # determine results from tool:
    cvg_constraints(settings) <- list("annealing_DeltaG" = c("max" = deltaG.cutoff)) # filter!
    constraint.df <- check_constraints(primer.df, template.df, settings,
                        active.constraints = "primer_coverage")
    expect_equal(filtered.cvg, constraint.df$primer_coverage) 
    expect_equal(filtered.cvd.seqs, constraint.df$Covered_Seqs)
})

test_that("Efficiency Filter", {
    # check whether binding events are filtered correctly according to their efficiencies
    if (!check.tool.function()["OligoArrayAux"]) {
        # cannot test without OligoArrayAux
        skip("OligoArrayAux not available.")
    }
    data(Ippolito)
    primer.df <- primer.df[1:2,]
    # get baseline results if we don't filter
    cvg_constraints(settings) <- list("primer_efficiency" = c("min" = 0)) # no filtering
    constraint.df <- check_constraints(primer.df, template.df, settings,
                        active.constraints = "primer_coverage")
    # decide for a cutoff:
    eff.cutoff <- 0.1 # everything smalelr than 0.1 efficiency should be filtered
    # retrieve observed values
    eff.values <- lapply(strsplit(constraint.df$primer_efficiency, split = ","), as.numeric)
    sel.idx <- lapply(eff.values, function(x) which(x >= eff.cutoff))
    filtered.cvd.seqs <- sapply(seq_along(sel.idx), function(x) paste0(strsplit(constraint.df$Covered_Seqs[x], split = ",")[[1]][sel.idx[[x]]], collapse = ","))
    filtered.cvg <- sapply(sel.idx, length)
    # determine results from tool:
    cvg_constraints(settings) <- list("primer_efficiency" = c("min" = eff.cutoff)) # filter
    constraint.df <- check_constraints(primer.df, template.df, settings,
                        active.constraints = "primer_coverage")
    expect_equal(filtered.cvg, constraint.df$primer_coverage) 
    expect_equal(filtered.cvd.seqs, constraint.df$Covered_Seqs)
})

test_that("3prime mismatches", {
    # check filtering for mismatches at the 3' ends
    data(Ippolito)
    primer.df <- primer.df[1:2,]
    # get baseline results if we don't filter
    cvg_constraints(settings) <- list("terminal_mismatch_pos" = c("min" = 0)) # no filtering
    conOptions(settings)$allowed_mismatches <- 3
    constraint.df <- check_constraints(primer.df, template.df, settings,
                        active.constraints = "primer_coverage")
    # decide for a cutoff:
    terminal.cutoff <- 6 # everything smalelr than 0.1 efficiency should be filtered
    # retrieve observed values
    terminal.pos <- lapply(strsplit(constraint.df$terminal_mismatch_pos, split = ","), as.numeric)
    sel.idx <- lapply(terminal.pos, function(x) which(x >= terminal.cutoff))
    filtered.cvd.seqs <- sapply(seq_along(sel.idx), function(x) paste0(strsplit(constraint.df$Covered_Seqs[x], split = ",")[[1]][sel.idx[[x]]], collapse = ","))
    filtered.cvg <- sapply(sel.idx, length)
    # determine results from tool:
    cvg_constraints(settings) <- list("terminal_mismatch_pos" = c("min" = terminal.cutoff)) # filter
    constraint.df <- check_constraints(primer.df, template.df, settings,
                        active.constraints = "primer_coverage")
    expect_equal(filtered.cvg, constraint.df$primer_coverage) 
    expect_equal(filtered.cvd.seqs, constraint.df$Covered_Seqs)
})

test_that("basic_coverage", {
    # check that basic reported coverage is correct:
        # position of binding
        # mismatch positions
        # number of mismatches
        # covered seqs
        # coverage count
    data(Ippolito)
    primer.df <- primer.df[1:2,]
    template.df <- template.df[template.df$Identifier %in% c(4,5,8,9)]
    cvg_constraints(settings) <- list() # no advanced cvg requirements
    conOptions(settings)$allowed_mismatches <- 0
    constraint.df <- check_constraints(primer.df, template.df, settings,
                        active.constraints = "primer_coverage")
    expect_equal(constraint.df$primer_coverage, c(2,2))
    expect_equal(constraint.df$Coverage_Ratio, c(0.5,0.5))
    expect_equal(constraint.df$Nbr_of_mismatches_fw, c("0,0", "0,0"))
    expect_equal(constraint.df$Binding_Position_Start_fw, c("58,58", "58,58"))
    expect_equal(constraint.df$Binding_Position_End_fw, c("80,80", "80,80"))
    cvg_constraints(settings) <- list("terminal_mismatch_pos" = c(min = 6))
})
