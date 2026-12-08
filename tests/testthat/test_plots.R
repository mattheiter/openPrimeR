context("Plots")

# renders a plot completely, without warnings
render <- function(plot) {
    expect_s3_class(plot, "ggplot")
    expect_no_warning(ggplot2::ggplot_build(plot))
    expect_no_error(ggplot2::ggplotGrob(plot))
}

# a set without coverage leaves empty bars: warnings about them are fine
draws <- function(plot) {
    expect_s3_class(plot, "ggplot")
    suppressWarnings(ggplot2::ggplot_build(plot))
    expect_no_error(suppressWarnings(ggplot2::ggplotGrob(plot)))
}

test_that("the coverage plots render for one set", {
    data(Ippolito, envir = environment())
    primer.df <- evaluated(primer.df, template.df, settings)
    render(plot_template_cvg(primer.df, template.df))
    render(plot_template_cvg(primer.df, template.df, per.mismatch = TRUE))
    render(plot_cvg_vs_set_size(list(primer.df), list(template.df)))
})

test_that("the mismatch plot colours the bars by status", {
    data(Ippolito, envir = environment())
    primer.df <- evaluated(primer.df, template.df, settings)
    plot <- plot_template_cvg(primer.df, template.df, per.mismatch = TRUE)
    built <- ggplot2::ggplot_build(plot)
    expect_gt(length(unique(built$data[[1]]$fill)), 1)
    # the facets are the mismatch settings with their coverage
    expect_gt(length(unique(built$data[[1]]$PANEL)), 1)
})

test_that("the comparison plots render for several sets", {
    data(Comparison, envir = environment())
    templates <- template.data[1:4]
    sets <- Map(function(primers, templates) {
        evaluated(primers, templates, settings)
    }, primer.data[1:4], templates)
    draws(plot_template_cvg(sets, templates))
    draws(plot_template_cvg(sets, templates, per.mismatch = TRUE))
    draws(plot_cvg_vs_set_size(sets, templates))
    draws(plot_constraint(sets, settings))
})

test_that("the structure properties of several sets are plotted", {
    data(Comparison, envir = environment())
    sets <- Map(evaluated, primer.data[1:2], template.data[1:2],
        MoreArgs = list(settings = settings))
    structure <- c("self_dimerization", "cross_dimerization",
        "secondary_structure")
    draws(plot_constraint(sets, settings, active.constraints = structure))
    draws(plot_constraint(sets[[1]], settings, active.constraints = structure))
})

test_that("the property plot renders with missing values", {
    data(Ippolito, envir = environment())
    primer.df <- evaluated(primer.df, template.df, settings)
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
    primer.df <- evaluated(primer.df, template.df, settings)
    render(plot_primer_binding_regions(primer.df, template.df))
    render(plot_primer(primer.df[1, ], template.df))
    render(plot_primer(primer.df[1:3, ], template.df))
})

test_that("the plots render for a large set", {
    data(Ippolito, envir = environment())
    primer.df <- evaluated(primer.df, template.df, settings)
    big <- template.df[rep(seq_len(nrow(template.df)), 10), ]
    big$ID <- paste0("T", seq_len(nrow(big)))
    big$Identifier <- seq_len(nrow(big))
    primers <- primer.df[seq_len(min(30, nrow(primer.df))), ]
    done <- evaluated(primers, big, settings, "primer_coverage")
    render(plot_template_cvg(done, big))
    render(plot_template_cvg(done, big, per.mismatch = TRUE))
    render(plot_primer_binding_regions(done, big))
})

test_that("a set that covers nothing gives a message and no plot", {
    data(Ippolito, envir = environment())
    # the primers bind outside the leader: no coverage
    leader <- leader_templates(template.df)
    none <- evaluated(primer.df, leader, settings, "primer_coverage")
    expect_equal(sum(none$primer_coverage), 0)
    expect_message(expect_null(plot_template_cvg(none, leader)),
        "nothing to plot")
    mm <- function() plot_template_cvg(none, leader, per.mismatch = TRUE)
    expect_message(expect_null(mm()), "nothing to plot")
    expect_message(expect_null(plot_primer_binding_regions(none, leader)),
        "nothing to plot")
    expect_message(expect_null(plot_primer(none[1:2, ], template.df)),
        "nothing to plot")
})

test_that("the coverage plot shows the counts of the templates by group", {
    data(Ippolito, envir = environment())
    primer.df <- evaluated(primer.df, template.df, settings)
    data <- plot_template_cvg(primer.df, template.df)$data
    of <- function(status) {
        rows <- data[data$Status == status, ]
        stats::setNames(rows$Count, as.character(rows$Group))
    }
    wanted <- table(template.df$Group)
    available <- of("Available Templates")[names(wanted)]
    expect_equal(unname(available), as.integer(wanted))
    # identity coverage is part of the expected coverage, which is part of all
    identity <- of("Identity Coverage (I)")[names(wanted)]
    expected <- of("Expected Coverage (E)")[names(wanted)]
    expect_true(all(identity <= expected))
    expect_true(all(expected <= available))
})
