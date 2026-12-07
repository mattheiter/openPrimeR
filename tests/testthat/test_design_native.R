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

test_that("late repair removes bad cross dimers where a swap keeps coverage", {
    data(Ippolito)
    result <- suppressMessages(suppressWarnings(
        design_primers(template.df[1:40, ], "both", settings)))
    dimers <- result$report$dimers
    shown <- c("before", "after", "swaps", "attempts", "remaining", "seconds")
    expect_true(all(shown %in% names(dimers)))
    expect_lte(dimers$after, dimers$before)
    expect_equal(dimers$swaps, sum(dimers$attempts$accepted))
    # what is left is reported with a reason
    expect_equal(nrow(dimers$remaining), dimers$after)
    # a swap never lowers the coverage of a set
    expect_equal(result$report$fw$stop, "complete")
})

test_that("a stricter cutoff repairs more pairs without losing coverage", {
    data(Ippolito)
    sub <- template.df[1:40, ]
    run <- function(cutoff) {
        options <- design_options()
        options$cross.dimer <- cutoff
        options$cross.dimer.outer <- cutoff - 2
        design <- function() {
            design_primers_native(sub, "both", settings, 1, Inf, 1, NULL,
                "t", 0, options = options)
        }
        suppressMessages(suppressWarnings(design()))
    }
    lenient <- run(-100)
    strict <- run(-4)
    expect_equal(lenient$report$dimers$swaps, 0)
    d <- strict$report$dimers
    expect_gt(d$before, 0)
    expect_lte(d$after, d$before)
    expect_equal(d$swaps, sum(d$attempts$accepted))
    expect_lte(nrow(strict$opti), nrow(lenient$opti))
    expect_equal(sum(strict$report$pairs$forward & strict$report$pairs$reverse),
        sum(lenient$report$pairs$forward & lenient$report$pairs$reverse))
})

test_that("primers that differ at one position merge into a degenerate one", {
    data(Ippolito)
    sub <- template.df[1:30, ]
    design <- suppressMessages(suppressWarnings(
        design_primers(sub, "fw", settings)))
    set <- design$opti[1, ]
    one <- as.character(set$Forward)
    letters <- strsplit(one, "")[[1]]
    at <- 8
    letters[at] <- if (letters[at] == "A") "G" else "A"
    two <- paste(letters, collapse = "")
    both <- rbind(set, set)
    both$Forward <- c(one, two)
    options <- design_options()
    options$merge.delta <- 100
    result <- design_consolidate(both, "fw", sub, settings, 4, options)
    expect_equal(nrow(result$set), 1)
    expect_equal(sequence_degeneracy(as.character(result$set$Forward)), 2)
    before <- sequence_coverage(c(one, two), sub, settings, "fw")
    after <- sequence_coverage(as.character(result$set$Forward), sub,
        settings, "fw")
    expect_true(all(after[1, ][colSums(before) > 0]))
    # outside delta, or with too little degeneracy allowed: nothing merges
    merged_size <- function(degeneracy, delta) {
        options$merge.delta <- delta
        merged <- design_consolidate(both, "fw", sub, settings, degeneracy,
            options)
        nrow(merged$set)
    }
    expect_equal(merged_size(4, -100), 2)
    expect_equal(merged_size(1, 100), 2)
})

test_that("sequences merge to IUPAC codes", {
    expect_equal(merge_sequences("ACGT", "ACTT"), "ACKT")
    expect_equal(merge_sequences("ACGT", "ACGT"), "ACGT")
    expect_equal(sequence_degeneracy("ACKT"), 2)
    expect_equal(sequence_degeneracy("NNAC"), 16)
})
