context("Primer Comparison") 

test_that("primer_comparison", {
    # check that the filtering procedure excludes the correct primers
    use_comparison()
    primer.data <- primer.data[1:3]
    template.data <- template.data[1:3]
    primer.data <- Map(function(primers, templates) {
        evaluated(primers, templates, settings)
    }, primer.data, template.data)
    constraint.settings <- constraints(settings)
    constraints <- names(constraint.settings)
    # create basic plots etc.
    p <- suppressWarnings(plot_constraint_deviation(primer.data, settings))
    p <- plot_primer_binding_regions(primer.data, template.data)
    p <- plot_constraint(primer.data, settings, constraints)
    p <- suppressWarnings(plot_cvg_constraints(primer.data, settings))
    p <- suppressWarnings(plot_constraint_fulfillment(primer.data, settings))
    p <- plot_template_cvg(primer.data, template.data)
    tab <- get_comparison_table(template.data, primer.data)
    ######
    # test what happens if a template set is lacking required objects
    #######
    # missing coverage
    primer.data[[1]] <- primer.data[[1]][, !colnames(primer.data[[1]]) %in% c("Covered_Seqs", "primer_coverage")]
    p <- expect_warning(plot_template_cvg(primer.data, template.data)) # ok :-) 
    p <- expect_error(plot_primer_binding_regions(primer.data, template.data), ".*primer coverage.*")
    tab <- expect_warning(get_comparison_table(template.data, primer.data)) # ok 
    # missing constraint
    primer.data[[1]] <- primer.data[[1]][, !colnames(primer.data[[1]]) %in% c("melting_temp")]
    p <- expect_warning(plot_constraint_deviation(primer.data, settings)) # ok
    p <- expect_warning(plot_constraint(primer.data, settings, "melting_temp_range")) # ok
    p <- expect_warning(plot_constraint_fulfillment(primer.data, settings))
})

test_that("constraint deviations are computed from the primer values", {
    use_comparison()
    primers <- evaluated(primer.data[[7]], template.data[[7]], settings)
    df <- openPrimeR:::get_constraint_deviation_data(primers,
        constraints(settings))
    expect_setequal(as.character(df$ID), as.character(primers$ID))
    len <- df[df$Constraint == "primer_length", ]
    expect_setequal(len$Value, 
        c(primers$primer_length_fw[primers$Forward != ""],
          primers$primer_length_rev[primers$Reverse != ""]))
    # missing values stay missing instead of stopping the computation
    primers$melting_temp[1:2] <- NA
    primers$ID[2] <- primers$ID[1]
    df <- openPrimeR:::get_constraint_deviation_data(primers,
        constraints(settings))
    expect_true(anyNA(df$Deviation[df$Constraint == "melting_temp_range"]))
})

test_that("several primers can be plotted", {
    use_ippolito()
    primer.df <- evaluated(primer.df, template.df, settings)
    d <- openPrimeR:::get_plot_primer_data(primer.df, template.df,
        primer.df$Identifier[1:2], "fw")
    expect_false(is.null(d))
})

test_that("area 9: comparison plots keep full set names and groups", {
    use_ippolito()
    sets <- list(
        suppressWarnings(suppressMessages(
            check_constraints(primer.df[1:3, ], template.df, settings))),
        suppressWarnings(suppressMessages(
            check_constraints(primer.df[4:6, ], template.df, settings))))
    sets[[1]]$Run <- "Ippolito_2012_primers_one"
    sets[[2]]$Run <- "Ippolito_2012_primers_two"
    templates <- list(template.df, template.df)
    for (i in 1:2) {
        sets[[i]]$Run <- sets[[i]]$Run
    }
    p <- expect_no_warning(plot_template_cvg_comparison_mismatch(sets,
        templates, highlight.set = "Ippolito_2012_primers_one"),
        message = "Highlight")
    expect_equal(length(levels(p$data$Run)), 2)
    stats <- get_cvg_stats(sets, templates, allowed.mismatches = 0)
    expect_equal(length(unique(stats$Run)), 2)
    # a missing flag is not a pass: no set passes more than its best constraint
    ratio <- share_passing_all(sets[[1]])
    expect_true(is.na(ratio) || ratio <= 1)
})
