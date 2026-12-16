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
