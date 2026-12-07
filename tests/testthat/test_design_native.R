context("Design on the core")

small_design <- function(n = 40, direction = "fw", ...) {
    data(Ippolito, envir = environment())
    suppressMessages(suppressWarnings(
        design_primers(template.df[seq_len(n), ], direction, settings, ...)))
}

test_that("a design covers what it reports and says what it could reach", {
    data(Ippolito)
    result <- small_design(40)
    report <- result$report$fw
    expect_equal(report$stop, "complete")
    expect_lte(report$size, report$greedy_size)
    expect_lte(report$lower_bound, report$size)
    expect_equal(report$coverable, 40 - report$unreachable)
    expect_equal(report$subsets$covered[nrow(report$subsets)],
        report$coverable)
    expect_true(all(diff(report$subsets$covered) >= 0))
    covered <- as.numeric(get_cvg_ratio(result$opti, template.df[1:40, ]))
    expect_equal(covered * 40, report$coverable)
})

test_that("a design is repeatable and no rejected primer is selected", {
    one <- small_design(30)
    two <- small_design(30)
    expect_equal(one$opti$Forward, two$opti$Forward)
    data(Ippolito)
    limits <- design_hard_limits(settings)
    store <- property_store(as.character(one$opti$Forward))
    failed <- store_tiered(store, limits, PCR(settings))$failed
    expect_true(all(is.na(failed)))
})

test_that("both directions are designed with the same code", {
    result <- small_design(20, "both")
    expect_true(all(c("fw", "rev") %in% names(result$report)))
    expect_true(any(result$opti$Forward != ""))
    expect_true(any(result$opti$Reverse != ""))
})

test_that("a lower required coverage gives a set no larger", {
    full <- small_design(40)
    half <- small_design(40, required.cvg = 0.5)
    expect_lte(nrow(half$opti), nrow(full$opti))
    expect_equal(half$report$fw$stop, "target")
})

test_that("an impossible design ends with a report, not a loop", {
    data(Ippolito)
    constraints(settings)$gc_ratio <- c(min = 0.99, max = 1)
    constraintLimits(settings)$gc_ratio <- c(min = 0.99, max = 1)
    run <- function() {
        suppressMessages(design_primers(template.df[1:10, ], "fw", settings))
    }
    expect_warning(result <- run(), "No primers")
    expect_null(result)
})

test_that("diagnostic files are no longer written", {
    data(Ippolito)
    expect_message(
        design_primers(template.df[1:5, ], "fw", settings,
            cur.results.loc = tempfile()), "no longer used")
})

test_that("melting windows have the width of the allowed spread", {
    data(Ippolito)
    sub <- template.df[1:30, ]
    lengths <- filters(settings)$primer_length
    region <- conOptions(settings)$allowed_region_definition
    initial <- function() {
        get_initial_primers("t", sub, lengths, "fw", region, max.degen = 1,
            cluster.mismatches = 2)
    }
    candidates <- suppressMessages(initial())
    prep <- design_prepare(sub, "fw", candidates, settings)
    windows <- design_windows(list(prep), settings)
    spread <- unname(opti(settings)$melting_temp_diff["max"])
    if (!is.null(windows)) {
        expect_equal(windows$to - windows$from, rep(spread, nrow(windows)))
    }
    expect_true(is.null(windows) || nrow(windows) >= 1)
})

test_that("a pair design reports amplicons and keeps pair coverage", {
    data(Ippolito)
    result <- suppressMessages(suppressWarnings(
        design_primers(template.df[1:30, ], "both", settings)))
    pairs <- result$report$pairs
    expect_equal(nrow(pairs), 30)
    expect_true(all(c("forward", "reverse", "amplicon_ok") %in% names(pairs)))
    expect_true(all(c("fw", "rev") %in% names(result$report)))
    # the reverse set was designed for what the forward set covers
    expect_true(all(pairs$forward[pairs$reverse]))
})

test_that("the amplicon check uses the allowed lengths", {
    data(Ippolito)
    result <- suppressMessages(suppressWarnings(
        design_primers(template.df[1:20, ], "both", settings)))
    wide <- amplicon_report(result$opti, template.df[1:20, ], settings,
        c(1, 1e6))
    narrow <- amplicon_report(result$opti, template.df[1:20, ], settings,
        c(1, 2))
    both <- wide$forward & wide$reverse
    expect_equal(wide$amplicon_ok[both], rep(TRUE, sum(both)))
    expect_false(any(narrow$amplicon_ok))
})
