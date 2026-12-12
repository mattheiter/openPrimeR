context("Readable prints")

evaluated <- function() {
    data(Ippolito, envir = environment())
    suppressWarnings(suppressMessages(
        check_constraints(primer.df, template.df, settings)))
}

as_text <- function(x, ...) {
    paste(utils::capture.output(print(x, ...)), collapse = "\n")
}

test_that("an evaluated primer set shows numbers and failed constraints", {
    primers <- evaluated()
    ev <- evaluation(primers)
    out <- as_text(primers)
    expect_match(out, "Evaluation of 8 primers on 147 templates")
    expect_match(out, "Coverage: 123 of 147")
    expect_match(out, "Not covered:")
    expect_match(out, "Constraints not met: 8 of 8 primers")
    # every primer is listed once, with the constraints it does not meet
    for (id in substr(as.character(primers$ID), 1, 20)) {
        expect_match(out, id, fixed = TRUE)
    }
    passed <- ev$constraints$passed
    failed <- ev$constraints[!is.na(passed) & !passed, ]
    expect_match(out, "gc_ratio")
    expect_true("gc_ratio" %in% failed$constraint)
    expect_match(out, "constraint_values(x)", fixed = TRUE)
    # the same through show()
    shown <- paste(utils::capture.output(methods::show(primers)),
        collapse = "\n")
    expect_equal(shown, out)
})

test_that("a primer without an evaluation prints a short table", {
    data(Ippolito)
    out <- as_text(primer.df)
    expect_match(out, "not evaluated")
    expect_match(out, "check_constraints()", fixed = TRUE)
    expect_false(grepl("Structure_deltaG", out))
    expect_match(out, "Degeneracy")
})

test_that("a long primer set is cut with a note and n shows more", {
    primers <- evaluated()
    out <- as_text(primers, n = 3)
    expect_match(out, "... and 5 more primers", fixed = TRUE)
    expect_false(grepl("and [0-9]+ more primers", as_text(primers, n = Inf)))
    expect_error(as_text(primers, n = "x"), "number of rows")
})

test_that("full = TRUE keeps the old print and the data frame is unchanged", {
    primers <- evaluated()
    old <- as_text(primers, full = TRUE)
    expect_match(old, "Structure_deltaG|primer_length_fw")
    expect_true(is.data.frame(as.data.frame(primers)))
    expect_equal(nrow(head(primers, 2)), 2)
    expect_equal(primers$ID, as.data.frame(primers)$ID)
    expect_equal(dim(primers[1:2, 1:3]), c(2, 3))
})

test_that("templates print a summary with the binding regions", {
    data(Ippolito)
    out <- as_text(template.df)
    expect_match(out, "Templates: 147, 333 to 365 nt")
    expect_match(out, "Groups: IGHV3 (49)", fixed = TRUE)
    expect_match(out, "Forward binding region: 147 of 147 templates")
    expect_match(out, "Reverse binding region: 147 of 147 templates")
    expect_false(grepl("Allowed_Start_fw_initial_ali", out))
    expect_match(out, "... and 127 more templates", fixed = TRUE)
    expect_match(as_text(template.df, n = Inf), "IGHV7", fixed = FALSE)
    expect_match(as_text(template.df, full = TRUE), "Allowed_Start_fw")
})

test_that("templates without regions or with gaps print without failure", {
    data(Ippolito)
    bare <- as.data.frame(template.df)
    bare$Allowed_Start_fw <- NA_real_
    bare$Allowed_End_fw <- NA_real_
    out <- as_text(Templates(bare))
    expect_match(out, "Forward binding region: not set")
    expect_match(out, "assign_binding_regions()", fixed = TRUE)
    some <- as.data.frame(template.df)
    some$Allowed_Start_fw[1:3] <- NA_real_
    expect_match(as_text(Templates(some)), "3 without")
    expect_match(as_text(template.df[0, ]), "Templates: none")
    gap <- as.data.frame(template.df)[1:3, ]
    gap$Sequence <- sub("^(.{40})", "\\1---", gap$Sequence)
    expect_match(as_text(Templates(gap)), "Templates: 3")
})

test_that("the showcase set tells that the leader is not expressed", {
    data(Homo_sapiens_TRBV)
    expect_match(as_text(Homo_sapiens_TRBV), "not expressed")
    data(Enterovirus_A71_VP1)
    expect_match(as_text(Enterovirus_A71_VP1), "Templates: 144")
})

test_that("the result tables print a header, a limit and a note", {
    primers <- evaluated()
    coverage <- template_coverage(primers)
    expect_s3_class(coverage, "data.frame")
    out <- as_text(coverage, n = 5)
    expect_match(out, "Template coverage: 147 rows, 7 columns")
    expect_match(out, "... and 142 more rows", fixed = TRUE)
    expect_false(grepl("more rows", as_text(coverage, n = Inf)))
    # the rows keep the class that holds the print, and are still a data frame
    expect_equal(nrow(coverage[coverage$covered, ]), 123)
    expect_match(as_text(uncovered(primers)), "Templates not covered: 24 rows")
    expect_match(as_text(binding_events(primers)), "Binding events:")
    expect_match(as_text(constraint_values(primers), n = 2),
        "Constraint values: 120 rows")
    expect_match(as_text(primer_coverage(primers)), "Primer coverage: 8 rows")
})

test_that("set_summary prints like the header of the evaluation", {
    primers <- evaluated()
    out <- as_text(set_summary(primers))
    expect_match(out, "Evaluation of 8 primers on 147 templates")
    expect_match(out, "Coverage: 123 of 147")
    expect_match(out, "By group:")
    expect_match(out, "IGHV1")
    # the list is still a list
    summary <- set_summary(primers)
    expect_equal(summary$primers, 8)
    expect_true(is.data.frame(summary$by_group))
})

test_that("subsets print one line each", {
    primers <- evaluated()
    data(Ippolito)
    subsets <- suppressWarnings(suppressMessages(
        subset_primer_set(primers, template.df, k = 2)))
    out <- as_text(subsets)
    expect_match(out, "4 subsets of a primer set")
    expect_match(out, "[[1]] 2 primers, coverage 45.6%", fixed = TRUE)
    expect_match(out, "x[[i]]", fixed = TRUE)
    expect_equal(length(subsets), 4)
    expect_s4_class(subsets[[1]], "Primers")
    expect_equal(nrow(subsets[[2]]), 4)
})

test_that("the validation of binding regions starts with a summary", {
    data(Ippolito)
    out <- as_text(validate_binding_regions(template.df))
    expect_match(out, "Binding region validation (fw): 147 rows", fixed = TRUE)
    expect_match(out, "147 of 147 templates have a region")
    expect_match(out, "Status: ok (147)", fixed = TRUE)
})

test_that("the option sets the default number of rows", {
    primers <- evaluated()
    withr::local_options(openPrimeR.print_rows = 2)
    expect_match(as_text(primers), "and 6 more primers")
})

test_that("the comparison functions say what to pass", {
    primers <- evaluated()
    data(Ippolito)
    expect_error(get_comparison_table(primers, template.df),
        "wrong order: call get_comparison_table\\(templates, primers\\)")
    expect_error(get_comparison_table(1, 2), "Templates' and a 'Primers'")
    expect_error(suppressWarnings(primer_significance(primers, template.df)),
        "no templates")
})

test_that("typing the object prints it, S4 and S3 entities alike", {
    primers <- evaluated()
    data(Ippolito)
    subsets <- suppressWarnings(suppressMessages(
        subset_primer_set(primers, template.df, k = 4)))
    # capture.output(x) prints x as the console does for a typed name
    typed <- function(x) paste(utils::capture.output(x), collapse = "\n")
    expect_match(typed(primers), "Evaluation of 8 primers")
    expect_match(typed(template.df), "Templates: 147")
    expect_match(typed(uncovered(primers)), "Templates not covered")
    expect_match(typed(set_summary(primers)), "By group:")
    expect_match(typed(evaluation(primers)), "Tables: binding_events()",
        fixed = TRUE)
    expect_match(typed(subsets), "subsets of a primer set")
    # the S3 methods are registered: they work from the installed package
    classes <- c("Primers", "Templates", "ResultTable", "SetSummary",
        "PrimerSubsets", "Evaluation")
    found <- vapply(classes, function(class) {
        !is.null(utils::getS3method("print", class, optional = TRUE))
    }, logical(1))
    expect_true(all(found))
})

test_that("a set that covers nothing says why", {
    data(Ippolito)
    # forward primers that bind in the framework region, outside the leader
    leader <- assign_binding_regions(template.df, regions = c(1, 20))
    expect_message(
        suppressWarnings(check_constraints(primer.df, leader, settings)),
        "No primer covers a template")
    expect_message(
        suppressWarnings(check_constraints(primer.df, template.df, settings)),
        NA)
})

test_that("a design prints its primers, the summary and where the rest is", {
    data(Ippolito)
    templates <- template.df[1:20, ]
    design <- suppressMessages(design_primers(templates, "fw", settings))
    expect_s3_class(design, "DesignResult")
    expect_true(is.list(design))
    out <- capture.output(print(design))
    text <- paste(out, collapse = "\n")
    sequences <- as.character(design$opti$Forward)
    found <- vapply(sequences, grepl, logical(1), x = text, fixed = TRUE)
    expect_true(all(found))
    lines <- design_summary(design, quiet = TRUE)
    expect_true(all(lines %in% out))
    expect_match(text, "x\\$report")
    if (all(openPrimeR:::check_report_deps())) {
        expect_match(text, "create_report")
    }
    # the list stays a list
    expect_s4_class(design$opti, "Primers")
    expect_identical(design_summary(design, quiet = TRUE), lines)
})

test_that("a long design is cut and a design without primers says so", {
    data(Ippolito)
    templates <- template.df[1:20, ]
    design <- suppressMessages(design_primers(templates, "both", settings))
    expect_gt(nrow(design$opti), 1)
    out <- capture.output(print(design, n = 1))
    expect_true(any(grepl("more primers", out)))
    empty <- design
    empty$opti <- design$opti[0, ]
    out <- capture.output(print(empty))
    expect_match(out[1], "no primers were selected")
})

test_that("typing the settings shows their sections", {
    data(Ippolito)
    out <- capture.output(show(settings))
    text <- paste(out, collapse = "\n")
    titles <- c("Constraints", "Coverage Constraints", "PCR conditions",
        "Options")
    for (title in titles) {
        expect_match(text, title, fixed = TRUE)
    }
    expect_match(text, "melting_temp_range")
    expect_match(text, "Mg_concentration")
    # entries that no calculation uses are left out
    expect_false(grepl("use_taq_polymerase|cycles|stop_codon", text))
    expect_s4_class(withVisible(show(settings))$value, "DesignSettings")
})
