# Partner primers (ticket P04-01): primers of the reaction that bind outside
# the templates.

context("Partner primers")

quiet_check <- function(primers, env = parent.frame()) {
    suppressWarnings(suppressMessages(
        check_constraints(primers, env$template.df, env$settings)))
}

# the forward and the reverse primers of the Ippolito set, and a primer of the
# constant region (human IGHM) that no template holds
partner_data <- function(env = parent.frame()) {
    use_ippolito(env)
    env$fw <- env$primer.df[env$primer.df$Forward != "", ][1:3, ]
    # the Ippolito set has forward primers only: take reverse primers from the
    # ends of two templates
    ends <- as.character(env$template.df$Sequence[1:2])
    ends <- substr(ends, nchar(ends) - 19, nchar(ends))
    reverse <- openPrimeR:::core_reverse_complement(tolower(ends))
    rv <- data.frame(ID = c("r1", "r2"), Forward = "", Reverse = reverse,
        stringsAsFactors = FALSE)
    rv <- Primers(rv)
    rv$Run <- env$primer.df$Run[1]
    env$rv <- rv
    constant <- data.frame(ID = c("Cm", "Cg"),
        Forward = "", Reverse = c("atggagtcgggaaggaagtc",
            "ggaaggtgtgcacgccgctggtc"), stringsAsFactors = FALSE)
    one <- Primers(constant[1, ])
    two <- Primers(constant)
    one$Partner <- TRUE
    two$Partner <- TRUE
    env$partner <- one
    env$partners <- two
}

test_that("a partner leaves the coverage of a forward set unchanged", {
    partner_data()
    alone <- quiet_check(fw)
    with <- quiet_check(rbind(fw, partner))
    expect_gt(set_summary(alone)$coverage, 0)
    expect_identical(set_summary(with)$coverage, set_summary(alone)$coverage)
    expect_identical(lapply(template_coverage(with)$primers, as.character),
        lapply(template_coverage(alone)$primers, as.character))
    expect_identical(as.character(primer_coverage(with)$primer),
        as.character(fw$ID))
    expect_identical(set_summary(with)$primers, 3L)
    expect_identical(set_summary(with)$partners$primer, "Cm")
    expect_identical(set_summary(with)$partners$templates, 0L)
    expect_true(is.na(with$primer_coverage[with$ID == "Cm"]))
})

test_that("a partner counts for dimers and is marked in the constraints", {
    partner_data()
    with <- quiet_check(rbind(fw, partner))
    dimers <- evaluation(with)$dimers
    expect_true(all(c("self", "cross") %in%
                dimers$type[dimers$primer == "Cm"]))
    values <- constraint_values(with)
    expect_true(any(values$partner[values$primer == "Cm"]))
    expect_false(any(values$partner[values$primer != "Cm"]))
    failed <- openPrimeR:::failed_rows(evaluation(with)$constraints)
    expect_false("Cm" %in% failed$primer)
    # the spread of the melting temperatures is that of the set
    expect_true(is.na(with$melting_temp_diff[with$ID == "Cm"]))
    expect_identical(with$melting_temp_diff[with$ID != "Cm"],
        quiet_check(fw)$melting_temp_diff)
})

test_that("a partner is not one of the two directions of a set", {
    partner_data()
    alone <- quiet_check(rbind(fw, rv))
    with <- quiet_check(rbind(fw, rv, partners))
    expect_identical(set_summary(with)$coverage, set_summary(alone)$coverage)
    expect_identical(set_summary(with)$partners$primer, c("Cm", "Cg"))
    expect_identical(nrow(primer_coverage(with)), 5L)
    expect_identical(openPrimeR:::get_analysis_mode(rbind(fw, partners)), "fw")
})

test_that("without the flag set, results are those of the set", {
    partner_data()
    unflagged <- fw
    unflagged$Partner <- FALSE
    a <- quiet_check(fw)
    b <- quiet_check(unflagged)
    expect_identical(set_summary(a), set_summary(b))
    expect_null(constraint_values(b)$partner)
})

test_that("the output says what coverage assumes", {
    partner_data()
    with <- quiet_check(rbind(fw, partner))
    text <- paste(capture.output(print(set_summary(with))), collapse = "\n")
    expect_match(text, "3 primers and 1 partner primer")
    expect_match(text, "Coverage assumes that 1 partner primer \\(Cm\\) binds")
    printed <- paste(capture.output(print(with)), collapse = "\n")
    expect_match(printed, "partner")
})

test_that("a partner that melts elsewhere gives a warning with numbers", {
    partner_data()
    # 23 bases of GC 0.7 melt far above the primers of the set
    set <- rbind(fw, partners[2, ])
    expect_warning(
        suppressMessages(check_constraints(set, template.df, settings)),
        "Cg melts at [0-9]+ C, the set at .* C")
})

test_that("a partner that binds in the templates is off target", {
    partner_data()
    inside <- fw[1, ]
    inside$ID <- factor("inside")
    inside$Partner <- TRUE
    with <- quiet_check(rbind(fw[2:3, ], inside))
    events <- binding_events(with)
    mine <- events[events$primer == "inside", ]
    expect_gt(nrow(mine), 0)
    expect_true(all(mine$status == "off target"))
    expect_gt(set_summary(with)$partners$templates, 0)
    text <- capture.output(print(set_summary(with)))
    expect_match(paste(text, collapse = "\n"), "partner inside binds within")
})

test_that("statistics, subsets and filters leave partners out or keep them", {
    partner_data()
    with <- quiet_check(rbind(fw, partner))
    alone <- quiet_check(fw)
    expect_identical(get_cvg_ratio(with, template.df),
        get_cvg_ratio(alone, template.df))
    expect_identical(get_cvg_stats(with, template.df)$N_primer,
        get_cvg_stats(alone, template.df)$N_primer)
    subsets <- suppressMessages(subset_primer_set(with, template.df))
    holds <- vapply(subsets, function(x) "Cm" %in% x$ID, logical(1))
    expect_false(any(holds))
    strict <- settings
    constraints(strict)$primer_length <- c(min = 40, max = 50)
    filtered <- suppressWarnings(suppressMessages(filter_primers(
        rbind(fw, partner), template.df, strict,
        active.constraints = "primer_length")))
    expect_identical(as.character(filtered$ID), "Cm")
})

test_that("partners are read from files and written to them", {
    partner_data()
    fasta <- tempfile(fileext = ".fasta")
    writeLines(c(">Cm_rev", "ATGGAGTCGGGAAGGAAGTC"), fasta)
    read <- read_primers(fasta, partner = TRUE)
    expect_true(read$Partner)
    expect_error(read_primers(fasta, partner = 1), "TRUE or FALSE")
    # a set and a file of partners have runs of their own
    set <- rbind(fw, read)
    expect_identical(unique(set$Run), fw$Run[1])
    expect_identical(set$Partner, c(FALSE, FALSE, FALSE, TRUE))
    checked <- quiet_check(set)
    csv <- tempfile(fileext = ".csv")
    write_primers(checked, csv)
    again <- read_primers(csv)
    expect_identical(openPrimeR:::is_partner(again),
        c(FALSE, FALSE, FALSE, TRUE))
    write_primers(checked, csv, compact = TRUE)
    expect_identical(read.csv(csv)$Partner, c("", "", "", "yes"))
    write_primers(quiet_check(fw), csv, compact = TRUE)
    expect_null(read.csv(csv)$Partner)
})

test_that("sets of partners only, and name clashes, stop", {
    partner_data()
    expect_error(quiet_check(partner), "All primers are partners")
    clash <- partner
    clash$ID <- fw$ID[1]
    expect_error(quiet_check(rbind(fw, clash)), "name of a primer of the set")
})

test_that("a changed flag makes an evaluation stale", {
    partner_data()
    checked <- quiet_check(fw)
    checked$Partner <- c(TRUE, FALSE, FALSE)
    expect_error(evaluation(checked), "changed")
})

# Designing a set for given partners (ticket P04-02).

design_setup <- function(env = parent.frame()) {
    use_ippolito(env)
    env$sub <- env$template.df[1:20, ]
    env$design <- function(partners = NULL) {
        run <- function() {
            design_primers(env$sub, "fw", env$settings, partners = partners)
        }
        suppressWarnings(suppressMessages(run()))
    }
    env$reverse <- function(ids, sequences) {
        primers <- data.frame(ID = ids, Forward = "", Reverse = sequences,
            stringsAsFactors = FALSE)
        Primers(primers)
    }
}

designed <- function(result) {
    opti <- result$opti
    tolower(as.character(opti$Forward[!openPrimeR:::is_partner(opti)]))
}

covered <- function(result) {
    check <- suppressWarnings(suppressMessages(check_constraints(result)))
    set_summary(check)$coverage
}

test_that("a partner that clashes with no primer leaves the set", {
    design_setup()
    base <- design()
    partner <- reverse("Cm", "atggagtcgggaaggaagtc")
    with <- suppressMessages(design(partner))
    expect_identical(designed(with), designed(base))
    opti <- with$opti
    expect_equal(as.character(opti$ID[opti$Partner]), "Cm")
    expect_equal(as.character(opti$Reverse[opti$Partner]),
        "atggagtcgggaaggaagtc")
    expect_equal(covered(with), covered(base))
    text <- paste(capture.output(design_summary(with)), collapse = "\n")
    expect_match(text, "Partner primers +1 +\\(Cm\\)")
    expect_match(text, "Coverage assumes that 1 partner primer (Cm) binds.",
        fixed = TRUE)
    # the whole reaction goes into the order table
    expect_equal(sum(order_table(opti)$Partner == "yes"), 1)
    # one primer is allowed per designed primer only
    size <- length(designed(base))
    limited <- suppressWarnings(suppressMessages(
        design_primers(sub, "fw", settings, max.primers = size,
            partners = partner)))
    expect_length(designed(limited), length(designed(base)))
})

test_that("a primer that dimerizes with a partner is replaced", {
    design_setup()
    base <- design()
    first <- designed(base)[1]
    # pairs with the 3' end of the first primer
    end <- substring(first, nchar(first) - 11)
    sequence <- paste0("atatta",
        tolower(openPrimeR:::core_reverse_complement(end)))
    clash <- reverse("clash", sequence)
    with <- design(clash)
    expect_false(first %in% designed(with))
    expect_equal(covered(with), covered(base))
    opti <- with$opti
    expect_equal(tolower(as.character(opti$Reverse[opti$Partner])), sequence)
    expect_gt(with$report$dimers$before, 0)
    expect_equal(with$report$dimers$final, 0)
})

test_that("a dimer of two partners is reported, not repaired", {
    design_setup()
    two <- reverse(c("a", "b"),
        c("gatcgatcgggcccgggaaa", "tttcccgggcccgatcgatc"))
    with <- design(two)
    expect_equal(nrow(with$report$dimers$partners), 1)
    expect_equal(with$report$dimers$final, 0)
    text <- paste(capture.output(design_summary(with)), collapse = "\n")
    expect_match(text, "Dimer of the partners a and b")
})

test_that("a partner that binds within templates is named", {
    design_setup()
    x <- tolower(as.character(sub$Sequence[1]))
    inside <- openPrimeR:::core_reverse_complement(substring(x, 200, 221))
    with <- design(reverse("mid", inside))
    off <- with$report$off_target$primers
    expect_equal(off$primer[off$partner], "mid")
    expect_gt(off$sites[off$partner], 0)
    text <- paste(capture.output(design_summary(with)), collapse = "\n")
    expect_match(text, "partner mid binds within [0-9]+ of the templates")
})

test_that("the partners of a design are checked", {
    design_setup()
    sequence <- "acgtacgtacgtacgtac"
    both <- data.frame(ID = "both", Forward = sequence, Reverse = sequence,
        stringsAsFactors = FALSE)
    both <- Primers(both)
    expect_error(design(both), "not both")
})
