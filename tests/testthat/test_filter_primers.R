# Filtering without relaxation, from the cheapest constraint (ticket E5-05).

context("filter_primers")

quiet_filter <- function(primers, templates, settings, active) {
    suppressMessages(filter_primers(primers, templates, settings, active))
}

test_that("constraints are ordered by cost, set-dependent ones last", {
    given <- c("cross_dimerization", "primer_coverage", "gc_ratio",
        "melting_temp_diff", "self_dimerization", "primer_length",
        "melting_temp_range", "secondary_structure")
    expect_equal(openPrimeR:::order_by_cost(given),
        c("gc_ratio", "primer_length", "secondary_structure",
            "self_dimerization", "melting_temp_range", "primer_coverage",
            "melting_temp_diff", "cross_dimerization"))
    expect_equal(openPrimeR:::order_by_cost(character(0)), character(0))
    # a constraint of coverage without a cost goes with coverage
    expect_equal(openPrimeR:::order_by_cost(c("annealing_DeltaG", "gc_ratio")),
        c("gc_ratio", "annealing_DeltaG"))
})

test_that("filtering keeps no rejected primer and says why", {
    data(Ippolito)
    settings <- settings
    constraints(settings)$gc_ratio <- c(min = 0.55, max = 0.62)
    active <- c("gc_ratio", "primer_length")
    result <- quiet_filter(primer.df, template.df, settings, active)
    excluded <- attr(result, "excluded")
    expect_equal(nrow(result) + nrow(excluded), nrow(primer.df))
    expect_gt(nrow(excluded), 0)
    expect_gt(nrow(result), 0)
    expect_true(all(excluded$Exclusion_Reason %in% active))
    expect_false(any(result$ID %in% excluded$ID))
    ratio <- openPrimeR:::core_string_properties(result$Forward)$gc_ratio
    expect_true(all(ratio >= 0.55 & ratio <= 0.62))
    expect_s3_class(attr(result, "filter_stats"), "data.frame")
})

test_that("the result does not depend on the order the constraints are given", {
    data(Ippolito)
    settings <- settings
    constraints(settings)$gc_ratio <- c(min = 0.55, max = 0.62)
    constraints(settings)$no_runs <- c(max = 3)
    first <- c("gc_ratio", "no_runs")
    one <- quiet_filter(primer.df, template.df, settings, first)
    other <- quiet_filter(primer.df, template.df, settings, rev(first))
    expect_equal(one$ID, other$ID)
})

test_that("filtering always terminates, also when everything is rejected", {
    data(Ippolito)
    settings <- settings
    constraints(settings)$gc_ratio <- c(min = 0.99, max = 1)
    active <- c("gc_ratio", "primer_length")
    result <- quiet_filter(primer.df, template.df, settings, active)
    expect_equal(nrow(result), 0)
    expect_equal(nrow(attr(result, "excluded")), nrow(primer.df))
})
