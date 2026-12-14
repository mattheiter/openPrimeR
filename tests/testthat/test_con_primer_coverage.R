context("Primer coverage")

# the whole template is allowed: only binding events in the allowed region
# count as coverage
allow_whole <- function(templates) {
    templates$Allowed_Start_fw <- 1L
    templates$Allowed_End_fw <- templates$Sequence_Length
    templates$Allowed_Start_rev <- 1L
    templates$Allowed_End_rev <- templates$Sequence_Length
    templates
}

test_that("mismatches count only if they change no amino acid", {
    use_ippolito()
    template.df <- template.df[1:3, ]
    # reading frame: aga|tac|..., and the third template has a stop codon taa
    template.df$InputSequence <- c("agatacacccccccccccccc",
                                   "agatacagattacagattaca",
                                   "agataaagattacagattaca")
    template.df <- assign_binding_regions(template.df,
        regions = list(fw = c(1, 14), rev = c(1, 5)))
    # gataga and gataaa differ from gatac in the codon tac and make it a stop;
    # gatgaa turns the stop taa into tga
    seqs <- c("gataga", "gataaa", "gatgaa")
    fname <- tempfile("test.fasta")
    seqinr::write.fasta(as.list(seqs),
        as.list(paste0("testPrimer", 1:3, "_fw")), fname)
    primer.df <- read_primers(fname)
    conOptions(settings)$allowed_mismatches <- 1
    # no energy gate: the primers are too short to be bound at the annealing
    # temperature
    conOptions(settings)$min_bound <- 0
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
    use_ippolito()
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
    set <- assign_binding_regions(templates, regions = list(fw = c(1, 30)),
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
    use_ippolito()
    template.df <- allow_whole(template.df)
    primer.df <- primer.df[1:2, ]
    covered <- function(df) {
        strsplit(as.character(df$Covered_Seqs), ",")
    }
    # no event is removed without a limit on the binding
    conOptions(settings)$min_bound <- 0
    all.events <- with_sites(check_constraints(primer.df, template.df, settings,
        active.constraints = "primer_coverage"))
    energies <- lapply(strsplit(all.events$annealing_DeltaG, ","), as.numeric)
    expect_equal(lengths(energies), all.events$primer_coverage)
    expect_true(all(unlist(energies) < 0))
    # a larger share that has to be bound keeps fewer events, exactly those
    # whose free energy at the annealing temperature reaches the cutoff
    coverage <- function(bound) {
        conOptions(settings)$min_bound <- bound
        sum(with_sites(check_constraints(primer.df, template.df, settings,
            active.constraints = "primer_coverage"))$primer_coverage)
    }
    expect_equal(coverage(0), sum(all.events$primer_coverage))
    expect_lte(coverage(0.5), coverage(0))
    expect_lte(coverage(0.9), coverage(0.5))
    expect_lt(coverage(0.99), coverage(0))
    conOptions(settings)$min_bound <- 0.5
    events <- as.data.frame(binding_events(check_constraints(primer.df,
        template.df, settings, active.constraints = "primer_coverage")))
    events <- events[events$on_target & !is.na(events$annealing_margin) &
        events$mismatches <= conOptions(settings)$allowed_mismatches, ]
    expect_true(all(events$annealing_margin[events$status == "binds"] >= 0))
    weak <- events$reason %in% "binding too weak"
    expect_true(any(weak))
    expect_true(all(events$annealing_margin[weak] < 0))
})

test_that("3prime mismatches", {
    # check filtering for mismatches at the 3' ends
    use_ippolito()
    template.df <- allow_whole(template.df)
    primer.df <- primer.df[1:2,]
    # get baseline results if we don't filter
    cvg_constraints(settings) <- list("terminal_mismatch_pos" = c("min" = 0)) # no filtering
    conOptions(settings)$allowed_mismatches <- 3
    constraint.df <- with_sites(check_constraints(primer.df, template.df, settings,
                        active.constraints = "primer_coverage"))
    # decide for a cutoff:
    terminal.cutoff <- 6 # everything smalelr than 0.1 efficiency should be filtered
    # retrieve observed values
    terminal.pos <- lapply(strsplit(constraint.df$terminal_mismatch_pos, split = ","), as.numeric)
    sel.idx <- lapply(terminal.pos, function(x) which(x >= terminal.cutoff))
    filtered.cvd.seqs <- sapply(seq_along(sel.idx), function(x) paste0(strsplit(constraint.df$Covered_Seqs[x], split = ",")[[1]][sel.idx[[x]]], collapse = ","))
    filtered.cvg <- sapply(sel.idx, length)
    # determine results from tool:
    cvg_constraints(settings) <- list("terminal_mismatch_pos" = c("min" = terminal.cutoff)) # filter
    constraint.df <- with_sites(check_constraints(primer.df, template.df, settings,
                        active.constraints = "primer_coverage"))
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
    use_ippolito()
    primer.df <- primer.df[1:2,]
    template.df <- allow_whole(template.df)
    template.df <- template.df[template.df$Identifier %in% c(4,5,8,9)]
    # no advanced cvg requirements: a gate that nothing fails
    conOptions(settings)$min_bound <- 0
    conOptions(settings)$allowed_mismatches <- 0
    constraint.df <- with_sites(check_constraints(primer.df, template.df, settings,
                        active.constraints = "primer_coverage"))
    expect_equal(constraint.df$primer_coverage, c(2,2))
    expect_equal(constraint.df$Coverage_Ratio, c(0.5,0.5))
    expect_equal(constraint.df$Nbr_of_mismatches_fw, c("0,0", "0,0"))
    expect_equal(constraint.df$Binding_Position_Start_fw, c("58,58", "58,58"))
    expect_equal(constraint.df$Binding_Position_End_fw, c("80,80", "80,80"))
    cvg_constraints(settings) <- list("terminal_mismatch_pos" = c(min = 6))
})
