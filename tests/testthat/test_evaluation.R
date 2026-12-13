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
    parts <- c("events", "templates", "primers", "constraints", "dimers",
        "set", "settings")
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
    # the tables only differ in the class that controls the printing
    plain <- function(x) {
        class(x) <- setdiff(class(x), c("ResultTable", "SetSummary"))
        attr(x, "what") <- NULL
        attr(x, "after") <- NULL
        x
    }
    expect_s3_class(binding_events(ev), "data.frame")
    expect_identical(plain(binding_events(ev)), ev$events)
    expect_identical(plain(template_coverage(ev)), ev$templates)
    expect_identical(plain(constraint_values(ev)), ev$constraints)
    expect_identical(plain(set_summary(ev)), ev$set)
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
    # the example primers are forward primers: no rows for the reverse direction
    expect_setequal(length_rows$direction, "fw")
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

test_that("an evaluation is not attached to what it does not describe", {
    primers <- evaluated_set()
    # a subset has its own; the same primers twice, or none, have none
    expect_equal(nrow(evaluation(primers[1:2, ])$primers), 2)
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

test_that("a designed set carries its evaluation", {
    data(Ippolito, envir = environment())
    templates <- leader_templates(template.df)[1:30, ]
    result <- suppressMessages(suppressWarnings(
        design_primers(templates, "fw", settings)))
    ev <- evaluation(result$opti)
    expect_equal(nrow(ev$primers), nrow(result$opti))
    expect_equal(nrow(ev$templates), 30)
    # the evaluation agrees with the coverage the design reports
    expect_equal(ev$set$coverage, mean(ev$templates$covered))
    expect_gt(ev$set$coverage, 0)
})

# the stored sets of version 1 are evaluated with the settings of Ippolito
reference_sets <- function() {
    data(Ippolito, envir = environment())
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    lapply(ref$inputs$primers, function(primers) {
        suppressWarnings(suppressMessages(
            check_constraints(primers, ref$inputs$templates, settings,
                v1.columns = TRUE)))
    })
}

test_that("the evaluation counts what the coverage columns count", {
    for (primers in reference_sets()) {
        ev <- evaluation(primers)
        # includes expressed templates, where only sites that keep the amino
        # acids count
        expect_equal(ev$primers$covered, primers$primer_coverage)
    }
})

test_that("the statistics from the tables are those of get_cvg_stats", {
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    templates <- ref$inputs$templates
    sets <- reference_sets()
    for (name in names(sets)) {
        primers <- sets[[name]]
        for (total in c(FALSE, TRUE)) {
            # without the evaluation the columns of the primers are the source
            plain <- primers
            attr(plain, "evaluation") <- NULL
            old <- get_cvg_stats(plain, templates, total.percentages = total)
            new <- get_cvg_stats(primers, templates, total.percentages = total)
            columns <- intersect(colnames(old), colnames(new))
            if (name == "mixed") {
                # a primer without partner binds templates of a group
                # without covering them
                columns <- setdiff(columns, c("N_primer", "N_primer_fw"))
            }
            expect_equal(old[, columns], new[, columns],
                check.attributes = FALSE, info = paste(name, total))
        }
    }
})

test_that("coverage at fewer mismatches agrees with the columns", {
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    templates <- ref$inputs$templates
    sets <- reference_sets()[c("fw", "rev", "both")]
    for (name in names(sets)) {
        primers <- sets[[name]]
        plain <- primers
        attr(plain, "evaluation") <- NULL
        for (k in c(0, 1, 2)) {
            for (definition in "constrained") {
                old <- get_cvg_stats(plain, templates, allowed.mismatches = k,
                    cvg.definition = definition)
                new <- get_cvg_stats(primers, templates, allowed.mismatches = k,
                    cvg.definition = definition)
                columns <- intersect(colnames(old), colnames(new))
                expect_equal(old[, columns], new[, columns],
                    check.attributes = FALSE,
                    info = paste(name, k, definition))
            }
        }
    }
})

test_that("get_cvg_stats reads the evaluation and has a fallback", {
    primers <- reference_sets()$fw
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    templates <- ref$inputs$templates
    state <- attr(primers, "evaluation")
    stats <- get_cvg_stats(primers, templates)
    expect_false(is.null(state$value))
    expect_equal(stats$primer_coverage[1], sum(state$value$templates$covered))
    # primers whose evaluation is too large for tables use their columns
    state$too_large <- TRUE
    state$value <- NULL
    expect_equal(get_cvg_stats(primers, templates)$primer_coverage[1],
        stats$primer_coverage[1])
    expect_null(state$value)
})

test_that("sites that change an amino acid do not cover", {
    data(Ippolito, envir = environment())
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    primers <- suppressWarnings(suppressMessages(
        check_constraints(ref$inputs$primers$fw, ref$inputs$templates,
            settings)))
    events <- binding_events(primers)
    why <- events$reason
    changed <- events[!is.na(why) & why == "changes an amino acid", ]
    expect_gt(nrow(changed), 0)
    expect_true(all(changed$status == "rejected"))
    expect_true(all(changed$mismatches > 0))
    # turning the rule off counts them again, as version 1 did
    conOptions(settings)$amino_acid_rule <- 0
    open <- suppressWarnings(suppressMessages(
        check_constraints(ref$inputs$primers$fw, ref$inputs$templates,
            settings)))
    expect_gt(sum(primer_coverage(open)$n_covered),
        sum(primer_coverage(primers)$n_covered))
})

test_that("the mismatch plots give the same data from the evaluation", {
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    templates <- ref$inputs$templates
    sets <- reference_sets()
    for (name in names(sets)) {
        primers <- sets[[name]]
        plain <- primers
        attr(plain, "evaluation") <- NULL
        for (f in list(
            function(x) get_cvg_stats_primer(x, templates),
            function(x) openPrimeR:::get_template_cvg_data(x, templates),
            function(x) openPrimeR:::prepare_template_cvg_mm_data(x, templates),
            function(x) openPrimeR:::get_primer_cvg_mm_plot_df(x, templates),
            function(x) {
                openPrimeR:::update_primer_cvg(x, templates, 2)[,
                    c("primer_coverage", "Covered_Seqs")]
            })) {
            expect_equal(suppressWarnings(f(primers)),
                suppressWarnings(f(plain)), info = name)
        }
    }
})

test_that("the binding position plots give the same data from the evaluation", {
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    templates <- ref$inputs$templates
    sets <- reference_sets()
    regions <- openPrimeR:::primer_binding_regions_data
    plot_data <- openPrimeR:::get_plot_primer_data
    same <- function(f, ...) {
        with <- primers
        without <- primers
        attr(without, "evaluation") <- NULL
        expect_equal(suppressWarnings(f(with, ...)),
            suppressWarnings(f(without, ...)), info = info)
    }
    for (name in names(sets)) {
        primers <- sets[[name]]
        for (relation in c("fw", "rev")) {
            for (direction in c("both", "fw", "rev")) {
                info <- paste(name, relation, direction)
                same(regions, templates, direction, NULL, relation)
            }
            for (id in list(NULL, primers$Identifier[1])) {
                info <- paste(name, relation, length(id))
                same(plot_data, templates[1:40, ], id, relation)
            }
        }
    }
})

test_that("binding positions of a group name the directions of the primers", {
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    primers <- reference_sets()$fw
    found <- suppressWarnings(openPrimeR:::primer_binding_regions_data(
        primers, ref$inputs$templates, "fw", c("IGHV1", "IGHV4"), "fw"))
    expect_gt(nrow(found), 0)
    expect_false(anyNA(found$Direction))
    expect_true(all(found$Direction == "fw"))
})

test_that("the evaluation survives subsetting and combining", {
    data(Ippolito)
    checked <- suppressWarnings(suppressMessages(
        check_constraints(primer.df[1:6, ], template.df, settings)))
    whole <- evaluation(checked)
    part <- checked[2:4, ]
    expect_false(is.null(attr(part, "evaluation")))
    ev <- evaluation(part)
    expect_equal(sort(as.character(ev$primers$primer)),
        sort(as.character(part$ID)))
    # the events of a primer are the same as in the evaluation of the set
    keep <- whole$events$primer %in% as.character(part$ID)
    arrange <- function(events) {
        events[order(events$primer, events$template, events$direction), ]
    }
    mine <- arrange(ev$events)
    theirs <- arrange(whole$events[keep, ])
    expect_equal(nrow(mine), nrow(theirs))
    expect_equal(mine$status, theirs$status)
    # the coverage is that of the part, not of the whole
    expect_lte(set_summary(ev)$coverage, set_summary(whole)$coverage)
    expect_equal(set_summary(ev)$primers, 3)
    # combining evaluated parts gives the evaluation of their union
    both <- rbind(checked[1:2, ], checked[5:6, ])
    expect_equal(evaluation(both)$set$primers, 4)
    # columns taken out leave no evaluation, and so does a change in place
    expect_null(attr(checked[, c("ID", "Forward", "Reverse")], "evaluation"))
    changed <- part
    changed$Forward[1] <- "ACGTACGTACGTACGTACGT"
    expect_error(evaluation(changed), "changed after")
    expect_null(evaluation_if_possible(changed))
    # primers without an evaluation stay without
    plain <- primer.df[1:3, ]
    expect_null(attr(plain, "evaluation"))
})

test_that("the covered templates come from the evaluation without the column", {
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    templates <- ref$inputs$templates
    for (name in names(reference_sets())) {
        primers <- reference_sets()[[name]]
        by_column <- covered_indices(primers, templates)
        bare <- primers
        bare$Covered_Seqs <- NULL
        by_events <- covered_indices(bare, templates)
        # a primer that covers nothing has NULL or an empty vector
        tidy <- function(x) {
            lapply(x, function(i) sort(unique(as.integer(i[!is.na(i)]))))
        }
        expect_equal(tidy(by_events), tidy(by_column), info = name)
    }
    # the coverage matrix and the redundant primers follow
    primers <- reference_sets()$fw
    bare <- primers
    bare$Covered_Seqs <- NULL
    expect_equal(unname(get_coverage_matrix(bare, templates)),
        unname(get_coverage_matrix(primers, templates)))
    plain <- bare[1:2, c("ID", "Forward", "Reverse")]
    expect_error(covered_indices(plain, templates), "No evaluation")
})

test_that("the statistics of a set need no binding columns", {
    for (name in names(reference_sets())) {
        primers <- reference_sets()[[name]]
        mode <- get_analysis_mode(primers)
        with_columns <- suppressWarnings(
            primer_set_parameter_stats(primers, mode, NULL))
        bare <- primers
        pattern <- "^Relative_|^Nbr_of_mismatches|^Mismatch_pos|^Basic_|^Off_"
        gone <- grep(pattern, colnames(bare), value = TRUE)
        for (column in gone) {
            bare[[column]] <- NULL
        }
        without <- suppressWarnings(
            primer_set_parameter_stats(bare, mode, NULL))
        wanted <- c("Binding_Range_fw", "Binding_Range_rev",
            "Nbr_of_mismatches_fw", "Nbr_of_mismatches_rev")
        shown <- intersect(colnames(with_columns), wanted)
        expect_true(length(shown) > 0, info = name)
        expect_equal(without[, shown, drop = FALSE],
            with_columns[, shown, drop = FALSE], info = name)
    }
})

test_that("the coverage spreadsheet needs no binding columns", {
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    templates <- ref$inputs$templates
    for (name in names(reference_sets())) {
        primers <- reference_sets()[[name]]
        bare <- primers
        pattern <- paste0("^Relative_|^Nbr_of_mismatches|^Mismatch_pos|",
            "^Basic_|^Off_|^Covered_Seqs")
        gone <- grep(pattern, colnames(bare), value = TRUE)
        for (column in gone) {
            bare[[column]] <- NULL
        }
        expect_equal(max_site_mismatches(bare), max_site_mismatches(primers),
            info = name)
        for (m in 0:2) {
            for (constraint in list(NULL, "annealing_DeltaG")) {
                info <- paste(name, m, length(constraint))
                by_events <- coverage_matrix_at(bare, templates, m, constraint)
                by_columns <- coverage_matrix_at(primers, templates, m,
                    constraint)
                expect_equal(unname(by_events), unname(by_columns), info = info)
            }
        }
    }
    skip_if_not_installed("openxlsx")
    primers <- reference_sets()$fw
    bare <- primers
    gone <- grep("^Nbr_of_mismatches|^Covered_Seqs", colnames(bare),
        value = TRUE)
    for (column in gone) {
        bare[[column]] <- NULL
    }
    file <- tempfile(fileext = ".xlsx")
    on.exit(unlink(file))
    create_coverage_xls(bare, ref$inputs$templates, file, settings)
    expect_true(file.exists(file))
})

test_that("the coverage columns follow from the binding events", {
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    templates <- ref$inputs$templates
    strict <- settings
    conOptions(strict)$allowed_mismatches <- 3
    cvg <- cvg_constraints(strict)
    cvg$terminal_mismatch_pos["min"] <- 3
    cvg_constraints(strict) <- cvg
    prefixes <- c(on_target = "", off_target = "Off_")
    for (used in list(settings, strict)) {
        for (name in names(ref$inputs$primers)) {
            primers <- suppressWarnings(suppressMessages(
                check_constraints(ref$inputs$primers[[name]], templates,
                    used, v1.columns = TRUE)))
            # the columns describe the sites of covered templates
            events <- openPrimeR:::covering_events(
                find_binding_events(primers, templates, used), primers,
                templates, openPrimeR:::design_options(used)$amplicon)
            for (mode in names(prefixes)) {
                new <- event_coverage_columns(events, primers, templates, mode)
                for (column in colnames(new)) {
                    old <- primers[[paste0(prefixes[[mode]], column)]]
                    expect_equal(as.character(new[[column]]),
                        as.character(old), info = paste(name, mode, column))
                }
            }
        }
    }
})

test_that("the value columns of coverage follow from the binding events", {
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    templates <- ref$inputs$templates
    for (name in names(ref$inputs$primers)) {
        primers <- suppressWarnings(suppressMessages(
            check_constraints(ref$inputs$primers[[name]], templates,
                settings, v1.columns = TRUE)))
        events <- openPrimeR:::covering_events(
            find_binding_events(primers, templates, settings), primers,
            templates, openPrimeR:::design_options(settings)$amplicon)
        new <- event_value_columns(events, primers, templates)
        for (column in colnames(new)) {
            if (column == "mean_annealing_DeltaG") {
                expect_equal(new[[column]], primers[[column]], info = name)
            } else {
                expect_identical(as.character(new[[column]]),
                    as.character(primers[[column]]),
                    info = paste(name, column))
            }
        }
    }
})

test_that("the strings of the binding sites are built on request", {
    data(Ippolito, envir = environment())
    pattern <- "^Covered_Seqs$|^Nbr_of_mismatches|^Off_"
    checked <- function(...) {
        suppressWarnings(suppressMessages(check_constraints(
            primer.df[1:3, ], template.df, settings, ...)))
    }
    plain <- checked()
    expect_length(grep(pattern, colnames(plain)), 0)
    expect_true("primer_coverage" %in% colnames(plain))
    requested <- checked(v1.columns = TRUE)
    expect_gt(length(grep(pattern, colnames(requested))), 0)
    # the same coverage either way, and the sites are in the evaluation
    expect_equal(plain$primer_coverage, requested$primer_coverage)
    tidy <- function(x) lapply(unname(x), function(i) sort(unname(i)))
    expect_equal(tidy(openPrimeR:::covered_indices(plain, template.df)),
        tidy(openPrimeR:::covered_indices(requested, template.df)))
    filtered <- suppressWarnings(suppressMessages(filter_primers(
        primer.df, template.df, settings,
        active.constraints = c("gc_clamp", "primer_coverage"))))
    expect_length(grep(pattern, colnames(filtered)), 0)
    expect_gt(nrow(binding_events(filtered)), 0)
})

test_that("sites read from saved columns equal those of the events", {
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    templates <- ref$inputs$templates
    sets <- reference_sets()
    for (name in names(sets)) {
        primers <- sets[[name]]
        legacy <- openPrimeR:::legacy_events(primers, templates)
        events <- openPrimeR:::find_binding_events(primers, templates, settings)
        for (mode in c("on_target", "off_target")) {
            found <- do.call(rbind, lapply(c("fw", "rev"), function(d) {
                s <- openPrimeR:::event_sites(events, primers, templates, d,
                    mode)
                if (nrow(s) == 0) {
                    return(NULL)
                }
                data.frame(primer = as.character(primers$ID[s$primer]),
                    template = as.character(templates$ID[s$template]),
                    direction = d, start = s$start, end = s$end,
                    mismatches = s$mismatches, stringsAsFactors = FALSE)
            }))
            old <- legacy[legacy$on_target == (mode == "on_target"), ]
            old <- data.frame(primer = old$primer, template = old$template,
                direction = old$direction, start = old$start, end = old$end,
                mismatches = old$mismatches, stringsAsFactors = FALSE)
            if (is.null(found)) {
                found <- old[0, ]
            }
            key <- function(x) {
                x <- x[order(x$primer, x$template, x$direction), ]
                rownames(x) <- NULL
                x
            }
            keep <- paste(found$primer, found$template) %in%
                paste(old$primer, old$template)
            expect_equal(key(found[keep, ]), key(old), info = paste(name, mode))
        }
    }
})

test_that("a report table of primers of both directions shows the pairs", {
    sets <- reference_sets()
    ref <- readRDS(testthat::test_path("reference", "v1_accessors.rds"))
    tab <- openPrimeR:::view_primers_report(sets$both, ref$inputs$templates)
    expect_equal(colnames(tab), c("ID", "Forward", "Reverse", "Amplification"))
    single <- openPrimeR:::view_primers_report(sets$fw, ref$inputs$templates)
    expect_equal(colnames(single)[1:3],
        c("ID", "Sequence", "Amplification"))
})

test_that("the documented columns are those of the results", {
    data(Ippolito, envir = environment())
    primers <- evaluated(primer.df, template.df, settings)
    found <- openPrimeR:::result_columns_found(primers)
    docs <- openPrimeR:::result_column_docs()
    expect_false(anyDuplicated(docs[c("table", "column")]) > 0)
    expect_true(all(nzchar(docs$meaning)))
    for (name in names(found)) {
        documented <- docs$column[docs$table == name]
        expect_setequal(documented, found[[name]])
    }
})

test_that("the flags of the constraints are in the evaluation, not the table", {
    data(Ippolito, envir = environment())
    primers <- evaluated(primer.df, template.df, settings)
    internal <- "^EVAL_|^Tm_[CK]_|^DeltaH_|Dimer_Structure"
    expect_false(any(grepl(internal, colnames(primers))))
    # the readers find them through the evaluation, also after subsetting
    flags <- openPrimeR:::eval_flags(primers[2:4, ])
    expect_equal(nrow(flags), 3)
    kept <- openPrimeR:::evaluation_state(primers)$primers
    expected <- as.data.frame(kept)[2:4, colnames(flags)]
    rownames(expected) <- rownames(flags) <- NULL
    expect_equal(flags, expected)
    passed <- constraint_values(primers)
    one <- passed[passed$constraint == "gc_ratio", ]
    expect_equal(one$passed, as.logical(kept$EVAL_gc_ratio)[
        match(one$primer, kept$ID)])
    # the deprecated argument keeps them
    old <- suppressWarnings(suppressMessages(
        check_constraints(primer.df, template.df, settings, v1.columns = TRUE)
    ))
    expect_true("EVAL_gc_ratio" %in% colnames(old))
    expect_true("Tm_C_fw" %in% colnames(old))
})

test_that("area 6b: no value rows for a direction a set lacks", {
    data(Ippolito, envir = environment())
    primers <- primer.df[1:3, ]
    primers$Reverse <- ""
    primers$Direction <- "fw"
    checked <- suppressWarnings(suppressMessages(
        check_constraints(primers, template.df, settings)))
    values <- constraint_values(checked)
    expect_false(any(values$direction %in% "rev"))
    expect_true(any(values$direction %in% "fw"))
})

test_that("area 6b: fw-rev cross dimers try every ordered pair", {
    pcr <- openPrimeR:::pcr_list(4e-7, 0.05, 0.003, 0, 0.01, 8e-4)
    fw <- c("CAGGTGCAGCTGGTGGAGTC", "GAGGTGCAGCTGTTGGAGTC", "CCCCAAAAGGGG")
    rev <- c("TTTTTTTTTTTT", "GACTCCACCAGCTGCACCTG", "AAAAAAAAAAAA")
    found <- openPrimeR:::get_cross_dimers(fw, rev, pcr, mode = "asymmetric")
    pairs <- paste(found$Idx1, found$Idx2)
    # all 6 pairs with different indices, including the lower triangle
    expect_true(all(c("2 1", "3 1", "3 2", "1 2") %in% pairs))
    expect_false(any(found$Idx1 == found$Idx2))
    same <- openPrimeR:::get_cross_dimers(fw, fw, pcr, mode = "symmetric")
    expect_true(all(same$Idx1 < same$Idx2))
})

test_that("a pair covers what it amplifies, a single primer what it binds", {
    for (primers in reference_sets()) {
        ev <- evaluation(primers)
        pairs <- ev$primers$direction == "both"
        if (any(pairs)) {
            p <- ev$primers[pairs, ]
            expect_true(all(p$covered >= p$unique))
        }
    }
})

test_that("a primer covers what it helps to amplify, and is unique if lost", {
    # three templates; forward primers f1 and f2, reverse primer r1
    primers <- data.frame(ID = c("f1", "f2", "r1"),
        Forward = c("a", "c", ""), Reverse = c("", "", "g"),
        stringsAsFactors = FALSE)
    templates <- data.frame(ID = c("t1", "t2", "t3"), stringsAsFactors = FALSE)
    event <- function(primer, template, direction, start) {
        data.frame(primer = primer, template = template, status = "binds",
            direction = direction, start = start, end = start + 19L,
            stringsAsFactors = FALSE)
    }
    # t1: all three; t2: f1 without a partner; t3: f1 too far from r1
    events <- rbind(event("f1", "t1", "fw", 1L), event("f2", "t1", "fw", 5L),
        event("r1", "t1", "rev", 100L), event("f1", "t2", "fw", 1L),
        event("f1", "t3", "fw", 1L), event("r1", "t3", "rev", 900L))
    cover <- openPrimeR:::covering_matrix(events, primers, templates,
        c(70L, 500L))
    expect_equal(unname(rowSums(cover)), c(1, 1, 1))
    expect_equal(openPrimeR:::unique_coverage(cover, primers), c(0, 0, 1))
    kept <- openPrimeR:::covering_events(events, primers, templates,
        c(70L, 500L))
    expect_equal(sum(kept$status == "binds"), 3)
    # one direction: binding is all that is known
    forward <- primers[1:2, ]
    alone <- openPrimeR:::covering_matrix(events[events$direction == "fw", ],
        forward, templates, c(70L, 500L))
    expect_equal(unname(rowSums(alone)), c(3, 1))
    expect_equal(openPrimeR:::unique_coverage(alone, forward), c(2, 0))
})
