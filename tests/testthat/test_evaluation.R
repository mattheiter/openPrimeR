# The evaluation tables and their accessors (ticket E9-17).

context("Evaluation tables")

evaluated_set <- function() {
    data(Ippolito, envir = environment())
    primers <- primer.df[1:3, ]
    suppressWarnings(suppressMessages(
        check_constraints(primers, template.df, settings)))
}

test_that("check_constraints attaches the evaluation", {
    primers <- evaluated_set()
    ev <- evaluation(primers)
    expect_s3_class(ev, "Evaluation")
    expect_identical(evaluation(ev), ev)
    parts <- c("events", "templates", "primers", "constraints", "set",
        "settings")
    expect_named(ev, parts, ignore.order = TRUE)
})

test_that("the tables are computed once, when first read", {
    primers <- evaluated_set()
    state <- attr(primers, "evaluation")
    expect_true(is.environment(state))
    expect_null(state$value)
    first <- evaluation(primers)
    expect_false(is.null(state$value))
    expect_identical(evaluation(primers), first)
    # the stored inputs do not carry an evaluation themselves
    expect_null(attr(state$primers, "evaluation"))
})

test_that("the accessors return the tables", {
    ev <- evaluation(evaluated_set())
    expect_identical(binding_events(ev), ev$events)
    expect_identical(template_coverage(ev), ev$templates)
    expect_identical(constraint_values(ev), ev$constraints)
    expect_identical(set_summary(ev), ev$set)
    pc <- primer_coverage(ev)
    wanted <- c("n_covered", "coverage", "n_unique", "n_off_target", "passed")
    expect_true(all(wanted %in% names(pc)))
    expect_true(all(pc$coverage >= 0 & pc$coverage <= 1))
    expect_equal(pc$n_covered / ev$set$templates, pc$coverage)
    # a template is uncovered exactly when no primer covers it
    gaps <- uncovered(ev)
    expect_equal(nrow(gaps), sum(!ev$templates$covered))
    expect_equal(ev$set$coverage, mean(ev$templates$covered))
})

test_that("constraint values are numbers with their limits", {
    ev <- evaluation(evaluated_set())
    table <- constraint_values(ev)
    columns <- c("primer", "constraint", "direction", "value", "min", "max",
        "passed")
    expect_named(table, columns)
    expect_true(is.numeric(table$value))
    expect_true(all(table$primer %in% ev$primers$primer))
    length_rows <- table[table$constraint == "primer_length", ]
    expect_setequal(length_rows$direction, c("fw", "rev"))
    # per-event constraints are in the events, not here
    expect_false("annealing_DeltaG" %in% table$constraint)
    # the table agrees with the pass column of the primers
    failed <- unique(table$primer[!is.na(table$passed) & !table$passed])
    expect_setequal(ev$primers$primer[!ev$primers$passed], failed)
})

test_that("evaluate_set runs the evaluation", {
    data(Ippolito, envir = environment())
    ev <- suppressWarnings(suppressMessages(
        evaluate_set(primer.df[1:3, ], template.df, settings)))
    expect_s3_class(ev, "Evaluation")
    expect_equal(nrow(ev$primers), 3)
})

test_that("an evaluation is not attached after subsetting", {
    primers <- evaluated_set()
    expect_error(evaluation(primers[1:2, ]), "No evaluation")
    expect_error(evaluation(rbind(primers, primers)), "No evaluation")
    expect_error(evaluation(data.frame()), "No evaluation")
})

test_that("coverage is text only for display", {
    expect_equal(openPrimeR:::format_coverage(24, 25), "24 of 25 (96%)")
    expect_equal(openPrimeR:::format_coverage(69, 70), "69 of 70 (98.57%)")
    ev <- evaluation(evaluated_set())
    expect_true(is.numeric(ev$set$coverage))
    expect_true(is.numeric(primer_coverage(ev)$coverage))
    out <- capture.output(print(ev))
    expect_match(out[1], "Evaluation of 3 primers")
    expect_match(out[2], "^Coverage: [0-9]+ of [0-9]+ \\(")
})
