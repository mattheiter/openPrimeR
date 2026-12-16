# Result tables and the view with the columns of version 1 (ticket E5-03).

context("Result tables")

example_set <- function() {
    env <- new.env()
    use_ippolito(env)
    settings <- env$settings
    conOptions(settings)$amino_acid_rule <- 0
    templates <- env$template.df
    # the whole template is allowed, so that the primers bind
    templates$Allowed_Start_fw <- 1L
    templates$Allowed_End_fw <- templates$Sequence_Length
    templates$Allowed_Start_rev <- 1L
    templates$Allowed_End_rev <- templates$Sequence_Length
    list(primers = env$primer.df, templates = templates, settings = settings)
}

test_that("the view with the columns of version 1 agrees with the v1 columns", {
    x <- example_set()
    tables <- result_tables(x$primers, x$templates, x$settings)
    view <- v1_columns(tables, x$primers, x$templates)
    # the view counts events up to the gate of the settings
    reference <- openPrimeR:::with_gate(openPrimeR:::gate_cutoff(x$settings),
        x$settings, suppressWarnings(openPrimeR:::evaluate_basic_cvg(
            x$templates, x$primers, "fw", 5, "within",
            amino.acid.rule = FALSE)))
    for (name in names(view)) {
        expect_identical(as.character(view[[name]]),
            as.character(reference[[name]]), info = name)
    }
})

test_that("the tables are linked and say why a template is not covered", {
    x <- example_set()
    tables <- result_tables(x$primers, x$templates, x$settings)
    events <- tables$events
    expect_true(all(events$primer %in% x$primers$ID))
    expect_true(all(events$template %in% x$templates$ID))
    covered <- unique(events$template[events$status == "binds"])
    templates <- tables$templates
    expect_setequal(templates$template[templates$covered], covered)
    expect_true(all(is.na(templates$reason[templates$covered])))
    expect_false(anyNA(templates$reason[!templates$covered]))
    expect_equal(templates$n_primers, lengths(templates$primers))
    expect_equal(tables$set$coverage, mean(templates$covered))
    # a primer's unique coverage is what no other primer covers
    primers <- tables$primers
    expect_equal(sum(primers$unique),
        sum(templates$n_primers == 1 & templates$covered))
    expect_equal(sum(tables$set$uncovered), sum(!templates$covered))
    counts <- table(templates$group)
    by_group <- tables$set$by_group
    expect_equal(by_group$templates,
        as.integer(counts[by_group$group]))
})

test_that("a site that is not on target is a reason, not coverage", {
    x <- example_set()
    # primers bind the exons, but only the leaders are allowed
    leader <- x$templates
    leader$Allowed_End_fw <- 57L
    tables <- result_tables(x$primers, leader, x$settings)
    expect_equal(tables$set$coverage, 0)
    allowed <- c("binds outside the allowed region only",
        "no site within the allowed mismatches")
    expect_true(all(tables$templates$reason %in% allowed))
    expect_true(any(tables$events$status == "off target"))
})

test_that("a site that changes an amino acid is the reason, not one outside", {
    # template a: a site in the region is rejected by the amino acid rule, and
    # another site lies outside the region; b: only the site outside; c: none
    events <- data.frame(
        primer = c("p", "p", "p"), template = c("a", "a", "b"),
        direction = "fw", status = c("rejected", "off target", "off target"),
        reason = c("changes an amino acid", "outside the allowed region",
            "outside the allowed region"), stringsAsFactors = FALSE)
    primers <- data.frame(ID = "p", stringsAsFactors = FALSE)
    templates <- data.frame(ID = c("a", "b", "c"), stringsAsFactors = FALSE)
    cover <- matrix(FALSE, nrow = 1, ncol = 3)
    reason <- uncovered_reasons(events, primers, templates, cover)
    expect_equal(reason, c("changes an amino acid",
        "binds outside the allowed region only",
        "no site within the allowed mismatches"))
})

test_that("a rule on the 3' end rejects events with a reason", {
    x <- example_set()
    plain <- result_tables(x$primers, x$templates, x$settings)
    strict <- x$settings
    cvg_constraints(strict)$terminal_mismatch_pos <- c(min = 6)
    tables <- result_tables(x$primers, x$templates, strict)
    rejected <- tables$events[tables$events$status == "rejected", ]
    expect_true(nrow(rejected) > 0)
    # events are also rejected because they bind too weakly
    near <- rejected[rejected$reason %in% "mismatch at the 3' end", ]
    expect_true(nrow(near) > 0)
    expect_true(all(near$mismatch_3prime < 6))
    events <- tables$events
    close <- events$status == "binds" & events$mismatch_3prime < 6
    expect_false(any(close, na.rm = TRUE))
    expect_lt(tables$set$coverage, plain$set$coverage)
    expect_true("mismatch at the 3' end" %in% names(tables$set$uncovered))
})

test_that("a pair covers the templates that both of its primers bind", {
    x <- example_set()
    sequence <- as.character(x$templates$Sequence[1])
    forward <- substr(sequence, 100, 121)
    reverse <- as.character(Biostrings::reverseComplement(
        Biostrings::DNAString(substr(sequence, 180, 201))))
    primers <- data.frame(ID = c("pair_ok", "pair_one"), Direction = "both",
        Forward = c(forward, forward),
        Reverse = c(reverse, "ACGTACGTACGTACGTACGTACGT"),
        stringsAsFactors = FALSE)
    templates <- x$templates[1:3, ]
    settings <- x$settings
    conOptions(settings)$allowed_mismatches <- 0
    tables <- result_tables(primers, templates, settings)
    first <- tables$templates[tables$templates$template == templates$ID[1], ]
    expect_true(first$covered)
    expect_equal(first$amplicon_length, 180 - 100 + 22)
    expect_equal(first$primers[[1]], "pair_ok")
    pair_one <- tables$primers[tables$primers$primer == "pair_one", ]
    expect_equal(pair_one$covered, 0)
    # the second pair binds forward only: this is stated per event, not hidden
    events <- tables$events
    first_fw <- events$primer == "pair_one" & events$direction == "fw" &
        events$template == templates$ID[1]
    one <- events[first_fw, ]
    expect_true("binds" %in% one$status)
    expect_true(all(is.na(tables$templates$reason[tables$templates$covered])))
})

test_that("check_constraints computes each value once for a sequence", {
    x <- example_set()
    openPrimeR:::reset_session_store()
    computations <- function() {
        openPrimeR:::store_info(openPrimeR:::session_store())$computations
    }
    active <- c("gc_ratio", "no_runs", "melting_temp_range")
    compute <- openPrimeR:::compute_constraints
    inputs <- list(x$primers, "fw", x$templates, x$settings, active)
    run <- function() {
        suppressWarnings(do.call(compute, inputs))
    }
    run()
    first <- computations()
    expect_gt(first[["melting_lowest"]], 0)
    run()
    expect_equal(computations(), first)
})

test_that("the events of a set do not list sites that cannot bind", {
    # every site with a matching last base used to be reported (69,725 sites for
    # this set, 138 now), which made the final summary of a large design fail
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    use_ippolito()
    events <- suppressWarnings(openPrimeR:::find_binding_events(
        ref$inputs$primers$both, ref$inputs$templates, settings,
        max.sites = 5000))
    expect_false(attr(events, "summarized"))
    expect_lt(nrow(events), 1000)
})

test_that("mismatched positions are written site by site", {
    positions <- c(3L, 17L, 5L, 1L, 2L, 9L, 8L)
    expect_identical(openPrimeR:::mismatch_strings(c(2L, 0L, 1L, 3L, 1L),
        positions), c("(3,17)", "()", "(5)", "(1,2,9)", "(8)"))
    expect_identical(openPrimeR:::mismatch_strings(integer(0), integer(0)),
        character(0))
})
