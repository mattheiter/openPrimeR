test_that("designs made under different conditions are compared (P01-06)", {
    data(Ippolito)
    templates <- leader_templates(template.df)[1:20, ]
    strict <- settings
    conOptions(strict)$min_bound <- 0.9
    designs <- list(
        default = suppressMessages(suppressWarnings(
            design_primers(templates, "fw", settings))),
        strict = suppressMessages(suppressWarnings(
            design_primers(templates, "fw", strict))))
    # the two have the same run name before: they cannot be told apart
    expect_equal(unique(designs$default$opti$Run),
        unique(designs$strict$opti$Run))
    comparison <- compare_designs(designs, templates, list(settings, strict))
    expect_s3_class(comparison, "design_comparison")
    expect_equal(comparison$overview$design, c("default", "strict"))
    expect_equal(comparison$overview$primers,
        unname(vapply(designs, function(d) nrow(d$opti), numeric(1))))
    expect_equal(comparison$table$Primers, c("default", "strict"))
    expect_true(all(comparison$overview$covered <= 20))
    cvg_plot <- plot_cvg_vs_set_size(comparison$primers, comparison$templates)
    expect_s3_class(cvg_plot, "ggplot")
    expect_output(print(comparison), "Comparison of 2 designs")
    # one settings object for all
    same <- compare_designs(designs, templates, settings)
    expect_equal(nrow(same$overview), 2)
    expect_error(compare_designs(list(designs[[1]]), templates, settings),
        "named list")
    expect_error(compare_designs(unname(designs), templates, settings),
        "named list")
    expect_error(compare_designs(designs, templates, list(settings)),
        "one for each")
    expect_error(compare_designs(list(a = 1), templates, settings),
        "not a result")
})
