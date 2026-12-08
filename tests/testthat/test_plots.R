context("Plots")

# renders a plot completely, without warnings
render <- function(plot) {
    expect_s3_class(plot, "ggplot")
    expect_no_warning(ggplot2::ggplot_build(plot))
    expect_no_error(ggplot2::ggplotGrob(plot))
}

test_that("the coverage plots render for one set", {
    data(Ippolito, envir = environment())
    render(plot_template_cvg(primer.df, template.df))
    render(plot_template_cvg(primer.df, template.df, per.mismatch = TRUE))
    render(plot_cvg_vs_set_size(list(primer.df), list(template.df)))
})

test_that("the mismatch plot colours the bars by status", {
    data(Ippolito, envir = environment())
    plot <- plot_template_cvg(primer.df, template.df, per.mismatch = TRUE)
    built <- ggplot2::ggplot_build(plot)
    expect_gt(length(unique(built$data[[1]]$fill)), 1)
    # the facets are the mismatch settings with their coverage
    expect_gt(length(unique(built$data[[1]]$PANEL)), 1)
})

test_that("the comparison plots render for several sets", {
    data(Comparison, envir = environment())
    sets <- primer.data[1:4]
    templates <- template.data[1:4]
    render(plot_template_cvg(sets, templates))
    render(plot_template_cvg(sets, templates, per.mismatch = TRUE))
    render(plot_cvg_vs_set_size(sets, templates))
    render(plot_constraint(sets, settings))
})

test_that("the property plot renders with missing values", {
    data(Ippolito, envir = environment())
    primers <- primer.df
    primers$melting_temp[1:5] <- NA
    primers$EVAL_melting_temp_range[1:5] <- NA
    primers$Self_Dimer_DeltaG[3:8] <- NA
    render(plot_constraint(primers, settings))
    # a set of which every value is missing
    primers$melting_temp <- NA_real_
    expect_no_error(plot_constraint(primers, settings))
})

test_that("the binding plots render", {
    data(Ippolito, envir = environment())
    render(plot_primer_binding_regions(primer.df, template.df))
    render(plot_primer(primer.df[1, ], template.df))
    render(plot_primer(primer.df[1:3, ], template.df))
})

test_that("the plots render for a large set", {
    data(Ippolito, envir = environment())
    big <- template.df[rep(seq_len(nrow(template.df)), 10), ]
    big$ID <- paste0("T", seq_len(nrow(big)))
    big$Identifier <- seq_len(nrow(big))
    # the published primers bind outside the leader region of the templates
    big$Allowed_Start_fw <- 1L
    big$Allowed_End_fw <- big$Sequence_Length
    primers <- primer.df[seq_len(min(30, nrow(primer.df))), ]
    cvg <- function() {
        check_constraints(primers, big, settings, "primer_coverage")
    }
    evaluated <- suppressWarnings(cvg())
    render(plot_template_cvg(evaluated, big))
    render(plot_template_cvg(evaluated, big, per.mismatch = TRUE))
    render(plot_primer_binding_regions(evaluated, big))
})

test_that("a set that covers nothing gives a message and no plot", {
    data(Ippolito, envir = environment())
    # the primers bind outside the allowed region: no coverage
    run <- function() {
        check_constraints(primer.df, template.df, settings, "primer_coverage")
    }
    none <- suppressWarnings(run())
    expect_equal(sum(none$primer_coverage), 0)
    expect_message(expect_null(plot_template_cvg(none, template.df)),
        "nothing to plot")
    mm <- function() plot_template_cvg(none, template.df, per.mismatch = TRUE)
    expect_message(expect_null(mm()), "nothing to plot")
    expect_message(expect_null(plot_primer_binding_regions(none, template.df)),
        "nothing to plot")
    expect_message(expect_null(plot_primer(none[1:2, ], template.df)),
        "nothing to plot")
})
