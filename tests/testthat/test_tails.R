# 5' tails (ticket P03): ordered at the 5' end of the primers, not binding the
# templates. They count for dimers and hairpins only.

context("5' tails")

nextera <- "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"
nextera_rev <- "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"

tail_data <- function(env = parent.frame()) {
    use_ippolito(env)
    env$primers <- env$primer.df[1:4, ]
    env$tailed <- env$settings
    conOptions(env$tailed)$nonbinding_tail_fw <- nextera
}

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

energies <- c("Self_Dimer_DeltaG", "Cross_Dimer_DeltaG", "Structure_deltaG")
binding <- c("primer_coverage", "melting_temp", "primer_length_fw",
    "gc_ratio_fw", "gc_clamp_fw", "no_runs_fw", "no_repeats_fw")

test_that("the tails are settings that XML files keep", {
    tail_data()
    expect_identical(openPrimeR:::primer_tails(settings), c(fw = "", rev = ""))
    conOptions(tailed)$nonbinding_tail_rev <- tolower(nextera_rev)
    expect_identical(openPrimeR:::primer_tails(tailed),
        c(fw = nextera, rev = nextera_rev))
    file <- tempfile(fileext = ".xml")
    write_settings(tailed, file)
    again <- quiet(read_settings(file))
    expect_identical(openPrimeR:::primer_tails(again),
        openPrimeR:::primer_tails(tailed))
    expect_error(conOptions(tailed)$nonbinding_tail_fw <- "ACGU", "IUPAC")
    expect_error(conOptions(tailed)$nonbinding_tail_fw <- 5, "IUPAC")
    conOptions(tailed)$nonbinding_tail_fw <- ""
    conOptions(tailed)$nonbinding_tail_rev <- ""
    expect_false(openPrimeR:::has_tails(openPrimeR:::primer_tails(tailed)))
})

test_that("a tail changes dimers and hairpins only", {
    tail_data()
    check <- function(with.settings) {
        check_constraints(primers, template.df, with.settings, score = TRUE)
    }
    plain <- quiet(check(settings))
    conOptions(settings)$nonbinding_tail_fw <- ""
    empty <- quiet(check_constraints(primers, template.df, settings))
    for (column in c(binding, energies)) {
        expect_identical(empty[[column]], plain[[column]])
    }
    with <- quiet(check(tailed))
    for (column in c(binding, "Forward")) {
        expect_identical(with[[column]], plain[[column]])
    }
    expect_identical(binding_events(with), binding_events(plain))
    expect_false(identical(with$Cross_Dimer_DeltaG, plain$Cross_Dimer_DeltaG))
    # the dimers are those of the whole oligos
    whole <- openPrimeR:::native_dimer_data(
        paste0(nextera, primers$Forward), paste0(nextera, primers$Forward),
        PCR(tailed), TRUE)
    expect_equal(with$Self_Dimer_DeltaG, whole$DeltaG)
    expect_identical(set_summary(with)$tails, paste("forward", nextera))
    expect_null(set_summary(plain)$tails)
    expect_output(print(set_summary(with)), nextera, fixed = TRUE)
})

test_that("primers entered with their tail keep their binding part", {
    tail_data()
    with <- quiet(check_constraints(primers, template.df, tailed))
    entered <- primers
    entered$Forward <- paste0(nextera, primers$Forward)
    entered$primer_length_fw <- nchar(entered$Forward)
    run <- function() check_constraints(entered, template.df, tailed)
    expect_message(found <- suppressWarnings(run()),
        "4 of 4 forward primers carried the tail")
    for (column in c("Forward", binding, energies)) {
        expect_equal(found[[column]], with[[column]], info = column)
    }
    # only some of them: a warning, and the same result
    mixed <- primers
    mixed$Forward[1] <- entered$Forward[1]
    run <- function() {
        check_constraints(mixed, template.df, tailed,
            active.constraints = "self_dimerization")
    }
    expect_warning(found <- suppressMessages(run()),
        "1 of 4 forward primers carried")
    expect_identical(as.character(found$Forward), as.character(primers$Forward))
    expect_equal(found$Self_Dimer_DeltaG, with$Self_Dimer_DeltaG)
    only <- primers
    only$Forward[1] <- nextera
    expect_error(quiet(check_constraints(only, template.df, tailed)),
        "tail only")
})

test_that("long primers with a common start hint at a tail not set", {
    tail_data()
    entered <- primers
    entered$Forward <- paste0(nextera, primers$Forward)
    entered$primer_length_fw <- nchar(entered$Forward)
    messages <- testthat::capture_warnings(suppressMessages(check_constraints(
        entered, template.df, settings,
        active.constraints = "primer_length")))
    expect_true(any(grepl("nonbinding_tail_fw", messages)))
    messages <- testthat::capture_warnings(suppressMessages(check_constraints(
        primers, template.df, settings,
        active.constraints = "primer_length")))
    expect_false(any(grepl("nonbinding_tail", messages)))
})

test_that("an oligo of more than 60 bases is cut at its 5' end", {
    tail <- paste(rep("ACGGT", 8), collapse = "") # 40 bases
    binding.part <- c("ACGTACGTAACCGGTTACGT", "ACGTACGTAACCGGTTACGTA")
    whole <- openPrimeR:::join_tail(binding.part, tail)
    expect_identical(nchar(whole), c(60L, 60L))
    expect_identical(attr(whole, "cut"), c(0L, 1L))
    expect_identical(as.vector(whole)[2],
        substring(paste0(tail, binding.part[2]), 2))
    tail_data()
    conOptions(settings)$nonbinding_tail_fw <- paste0(tail, tail)
    run <- function() {
        check_constraints(primers, template.df, settings,
            active.constraints = c("self_dimerization",
                "cross_dimerization", "secondary_structure"))
    }
    expect_message(found <- suppressWarnings(run()), "longer than 60 bases")
    for (column in energies) {
        expect_false(anyNA(found[[column]]))
    }
})

test_that("an N of a tail pairs with nothing", {
    expect_identical(as.vector(openPrimeR:::join_tail("ACGN", "TTNNNNNNNN")),
        "TT........ACGN")
    ordered <- openPrimeR:::join_tail("ACGN", "TTNN", for.core = FALSE)
    expect_identical(as.vector(ordered), "TTNNACGN")
    tail_data()
    conOptions(settings)$nonbinding_tail_fw <- "ACGTTGCANNNNNNNNNN"
    wanted <- c("self_dimerization", "secondary_structure")
    run <- function() {
        check_constraints(primers, template.df, settings,
            active.constraints = wanted)
    }
    found <- quiet(run())
    expect_false(anyNA(found$Self_Dimer_DeltaG))
    expect_false(anyNA(found$Structure_deltaG))
})

test_that("each direction and each partner gets its tail", {
    tail_data()
    conOptions(tailed)$nonbinding_tail_rev <- nextera_rev
    primers$Partner <- NULL
    constant <- data.frame(ID = "Cg", Forward = "",
        Reverse = "ggaaggtgtgcacgccgctggtc", stringsAsFactors = FALSE)
    partner <- Primers(constant)
    partner$Partner <- TRUE
    set <- rbind(primers, partner)
    found <- quiet(check_constraints(set, template.df, tailed))
    whole <- openPrimeR:::whole_oligos(set, tailed)
    expect_identical(whole$Reverse[5],
        paste0(nextera_rev, "ggaaggtgtgcacgccgctggtc"))
    expect_identical(whole$Forward[1], paste0(nextera, primers$Forward[1]))
    expect_identical(as.character(found$Reverse),
        as.character(set$Reverse))
    expect_match(set_summary(found)$tails, "forward .*, reverse ")
})

test_that("what a tail does by itself is reported", {
    tail_data()
    # its own reverse complement: a self dimer whatever the primers are
    conOptions(settings)$nonbinding_tail_fw <- "GGCCGGCCGGCCGGCC"
    messages <- testthat::capture_warnings(suppressMessages(check_constraints(
        primers, template.df, settings,
        active.constraints = "self_dimerization")))
    expect_true(any(grepl("forward tail alone forms a self dimer", messages)))
    alone <- openPrimeR:::tail_findings(c(fw = nextera, rev = ""), settings)
    expect_length(alone, 0)
})

design <- function(templates, settings, ...) {
    quiet(design_primers(templates, "fw", settings, ...))
}

test_that("a design without a tail is as before, and one with a tail", {
    tail_data()
    templates <- template.df[1:40, ]
    plain <- design(templates, settings)
    empty <- settings
    conOptions(empty)$nonbinding_tail_fw <- ""
    expect_identical(design(templates, empty)$opti$Forward, plain$opti$Forward)
    expect_null(plain$report$tails)
    # a tail that holds the complement of a chosen primer: every other primer
    # would pair with it, so it has to go
    chosen <- as.character(plain$opti$Forward[1])
    clash <- openPrimeR:::core_reverse_complement(tolower(
        substring(chosen, nchar(chosen) - 14)))
    conOptions(empty)$nonbinding_tail_fw <- paste0("ACACAC", toupper(clash))
    found <- design(templates, empty)
    expect_false(chosen %in% as.character(found$opti$Forward))
    expect_identical(sum(found$report$binding$covered),
        sum(plain$report$binding$covered))
    expect_match(found$report$tails, "forward ACACAC")
    # the same whatever the number of threads
    withr::local_options(openPrimeR.cores = 1)
    quiet(parallel_setup(1))
    one <- design(templates, empty)
    quiet(parallel_setup(2))
    two <- design(templates, empty)
    quiet(parallel_setup(NULL))
    expect_identical(one$opti$Forward, two$opti$Forward)
    expect_identical(one$opti$Forward, found$opti$Forward)
})

test_that("a tail that pairs with itself leaves candidates", {
    tail_data()
    conOptions(settings)$nonbinding_tail_fw <- "GGCCGGCCGGCCGGCC"
    templates <- template.df[1:20, ]
    run <- function() design_primers(templates, "fw", settings)
    expect_warning(found <- suppressMessages(run()),
        "forward tail alone forms a self dimer")
    expect_gt(nrow(found$opti), 0)
})

test_that("the gate and the penalty ignore what the tail does alone", {
    tail_data()
    tail <- "GGCCGGCCGGCCGGCC"
    sequences <- as.character(primers$Forward)
    pcr <- PCR(settings)
    alone <- openPrimeR:::tail_floor(tail, "self_dimer", pcr)
    limits <- list(self_dimer = c(-5, NA))
    oligos <- paste0(tail, sequences)
    energy <- openPrimeR:::primer_property(oligos, "self_dimer", pcr)
    found <- openPrimeR:::design_gate(sequences, oligos, limits, tail, pcr,
        Inf)
    expect_identical(is.na(found$failed), energy >= min(alone, -5))
    deviations <- openPrimeR:::primer_deviations(sequences, settings,
        "self_dimerization", tails = tail)
    expect_true(all(deviations[energy >= alone, 1] == 0))
})

test_that("merged primers and partners count with their tails", {
    tail_data()
    conOptions(settings)$nonbinding_tail_fw <- nextera
    conOptions(settings)$nonbinding_tail_rev <- nextera_rev
    constant <- data.frame(ID = "Cg", Forward = "",
        Reverse = paste0(nextera_rev, "ggaaggtgtgcacgccgctggtc"),
        stringsAsFactors = FALSE)
    partner <- Primers(constant)
    found <- design(template.df[1:30, ], settings, partners = partner,
        max.degen = 16)
    whole <- openPrimeR:::whole_oligos(found$opti, settings)
    row <- which(found$opti$ID == "Cg")
    expect_identical(as.character(found$opti$Reverse[row]),
        "ggaaggtgtgcacgccgctggtc")
    expect_identical(whole$Reverse[row],
        paste0(nextera_rev, "ggaaggtgtgcacgccgctggtc"))
})

test_that("the order table gives the whole oligos", {
    tail_data()
    checked <- quiet(check_constraints(primers, template.df, tailed))
    file <- tempfile(fileext = ".csv")
    expect_message(write_primers(checked, file, compact = TRUE), nextera)
    table <- utils::read.csv(file)
    expect_identical(table$Sequence,
        paste0(nextera, toupper(primers$Forward)))
    expect_identical(table$Binding_Sequence, toupper(primers$Forward))
    expect_identical(table$Length, nchar(table$Sequence))
    expect_equal(table$Melting_Temperature_Binding,
        round(checked$melting_temp, 1))
    expect_false("Melting_Temperature" %in% names(table))
    # primers without an evaluation take the settings, or the table says so
    given <- function() {
        write_primers(primers, file, compact = TRUE, settings = tailed)
    }
    expect_message(given(), nextera)
    expect_identical(utils::read.csv(file)$Sequence, table$Sequence)
    expect_message(write_primers(primers, file, compact = TRUE),
        "without 5' tails")
    expect_identical(utils::read.csv(file)$Sequence,
        toupper(primers$Forward))
    # a design result carries its settings
    found <- design(template.df[1:20, ], tailed)
    quiet(write_primers(found, file, compact = TRUE))
    expect_true(all(startsWith(utils::read.csv(file)$Sequence, nextera)))
    # the other files hold the binding parts and read back as they are
    fasta <- tempfile(fileext = ".fasta")
    expect_message(write_primers(checked, fasta), "binding parts")
    read <- quiet(read_primers(fasta))
    again <- quiet(check_constraints(read, template.df, tailed))
    for (column in c(binding, energies)) {
        expect_equal(again[[column]], checked[[column]], info = column)
    }
})

test_that("a report names the tails and the product lengths", {
    tail_data()
    expect_identical(openPrimeR:::report_tails_html(primers, settings), "")
    text <- openPrimeR:::report_tails_html(primers, tailed)
    expect_match(text, nextera, fixed = TRUE)
    expect_match(text, "add 33 bp to every product")
    skip_if_not_installed("rmarkdown")
    skip_if_not(rmarkdown::pandoc_available())
    checked <- quiet(check_constraints(primers, template.df, tailed))
    file <- tempfile(fileext = ".html")
    quiet(create_report(checked, template.df, file, tailed))
    expect_true(any(grepl(nextera, readLines(file), fixed = TRUE)))
})
