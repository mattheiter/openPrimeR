context("Objects saved with version 1")

notice <- "is deprecated and will be removed in openPrimeR 2"

test_that("the conservation functions are deprecated", {
    data(Ippolito, envir = environment())
    two <- template.df[1:2]
    expect_warning(try(score_conservation(two), silent = TRUE), notice)
    select <- function() select_regions_by_conservation(two)
    expect_warning(try(select(), silent = TRUE), notice)
    plot <- function() plot_conservation(NULL, NULL, template.df[1:2])
    expect_warning(try(plot(), silent = TRUE), notice)
})

test_that("the primers of version 1 are updated", {
    list2env(as.list(v1_data("Ippolito")), environment())
    expect_true(any(grepl("specificity", names(primer.df))))
    expect_true(any(grepl("^Off_", names(primer.df))))
    new <- updateObject(primer.df)
    expect_s4_class(new, "Primers")
    expect_true(validObject(new))
    expect_equal(nrow(new), nrow(primer.df))
    old.columns <- "coverage_model|specificity|^Off_|^Basic_Off_"
    expect_false(any(grepl(old.columns, names(new))))
    # what version 2 uses stays
    kept <- c("Forward", "Reverse", "primer_coverage", "Covered_Seqs",
        "EVAL_primer_coverage", "constraints_passed")
    expect_true(all(kept %in% names(new)))
    expect_identical(new$Forward, primer.df$Forward)
    # again does not change it
    expect_identical(updateObject(new), new)
})

test_that("the settings of version 1 are updated", {
    list2env(as.list(v1_data("Ippolito")), environment())
    old <- settings
    old@constraint_settings@settings$allowed_other_binding_ratio <- 1
    old@constraint_settings@status[["allowed_other_binding_ratio"]] <- TRUE
    new <- updateObject(old)
    expect_s4_class(new, "DesignSettings")
    expect_false("allowed_other_binding_ratio" %in% names(conOptions(new)))
    expect_equal(names(cvg_constraints(new)), names(cvg_constraints(settings)))
    expect_equal(openPrimeR:::design_options(new)$gate,
        openPrimeR:::design_options(settings)$gate)
})

test_that("the templates and the bundled sets of version 1 are usable", {
    list2env(as.list(v1_data("Ippolito")), environment())
    list2env(as.list(v1_data("Comparison")), environment())
    expect_identical(updateObject(template.df), template.df)
    sets <- lapply(primer.data, updateObject)
    expect_true(all(vapply(sets, validObject, logical(1))))
    # old and updated primers evaluate to the same coverage
    only <- "primer_coverage"
    cvg <- function(primers) {
        run <- function() {
            check_constraints(primers[1:3, ], template.df, settings, only)
        }
        suppressWarnings(run())
    }
    a <- cvg(primer.data[[1]])
    b <- cvg(sets[[1]])
    expect_equal(a$primer_coverage, b$primer_coverage)
})
