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
    stratified <- function() {
        plot_template_cvg(primer.df, template.df, per.mismatch = TRUE)
    }
    render(suppressWarnings(stratified()))
    render(plot_cvg_vs_set_size(list(primer.df), list(template.df)))
})

test_that("the mismatch plot colours the bars by status", {
    data(Ippolito, envir = environment())
    primer.df <- evaluated(primer.df, template.df, settings)
    stratified <- function() {
        plot_template_cvg(primer.df, template.df, per.mismatch = TRUE)
    }
    plot <- suppressWarnings(stratified())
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
    stratified <- function() {
        plot_template_cvg(sets, templates, per.mismatch = TRUE)
    }
    draws(suppressWarnings(stratified()))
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
    render(suppressWarnings(plot_primer(primer.df[1, ], template.df)))
    render(suppressWarnings(plot_primer(primer.df[1:3, ], template.df)))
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
    render(suppressWarnings(plot_template_cvg(done, big, per.mismatch = TRUE)))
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
    mm <- function() {
        suppressWarnings(plot_template_cvg(none, leader, per.mismatch = TRUE))
    }
    expect_message(expect_null(mm()), "nothing to plot")
    expect_message(expect_null(plot_primer_binding_regions(none, leader)),
        "nothing to plot")
    old <- function() suppressWarnings(plot_primer(none[1:2, ], template.df))
    expect_message(expect_null(old()), "nothing to plot")
})

test_that("the coverage plot shows the counts of the templates by group", {
    data(Ippolito, envir = environment())
    primer.df <- evaluated(primer.df, template.df, settings)
    plot <- plot_template_cvg(primer.df, template.df)
    data <- plot$data
    wanted <- table(template.df$Group)
    expect_equal(sort(as.character(data$Group)), sort(names(wanted)))
    available <- stats::setNames(data$Available, as.character(data$Group))
    expect_equal(unname(available[names(wanted)]), as.integer(wanted))
    expect_true(all(data$Covered <= data$Available))
    expect_equal(data$Ratio, data$Covered / data$Available)
    # sorted by coverage, the title gives the total
    expect_false(is.unsorted(data$Ratio[order(as.integer(data$Group))]))
    total <- round(100 * sum(data$Covered) / sum(data$Available))
    expect_match(plot$labels$title, paste0(total, "%"), fixed = TRUE)
    counts <- paste0(sum(data$Covered), " of ", sum(data$Available))
    expect_match(plot$labels$title, counts, fixed = TRUE)
    expect_false(grepl("I =", plot$labels$title))
    # identity coverage is shown on request and is part of the expected one
    with.identity <- plot_template_cvg(primer.df, template.df, identity = TRUE)
    expect_gt(length(with.identity$layers), length(plot$layers))
    identity <- with.identity$layers[[length(with.identity$layers)]]$data
    ratio <- stats::setNames(data$Ratio, as.character(data$Group))
    within <- ratio[as.character(identity$Group)] + 1e-9
    expect_true(all(identity$Ratio <= within))
})

test_that("the coverage plot keeps uncovered groups and ungrouped templates", {
    data(Ippolito, envir = environment())
    templates <- template.df
    templates$Group[1:3] <- NA
    primer.df <- evaluated(primer.df[1, ], templates, settings)
    data <- plot_template_cvg(primer.df, templates)$data
    # every template is counted once
    expect_equal(sum(data$Available), nrow(templates))
    expect_true("(no group)" %in% data$Group)
    expect_equal(data$Available[data$Group == "(no group)"], 3)
    # groups that no primer covers are drawn, at zero
    uncovered <- setdiff(unique(stats::na.omit(templates$Group)),
        data$Group[data$Covered > 0])
    expect_true(length(uncovered) > 0)
    expect_true(all(uncovered %in% data$Group))
    expect_true(all(data$Ratio[data$Group %in% uncovered] == 0))
})

test_that("binding_depth counts the sites over each position", {
    sites <- data.frame(Run = "a", xmin = c(-5, -4, 2), xmax = c(-3, -1, 2),
        Count = c(2, 1, 4))
    depth <- binding_depth(sites)
    at <- stats::setNames(depth$Sites, depth$Position)
    expect_equal(unname(at[c("-5", "-4", "-3", "-2", "-1", "0", "2")]),
        c(2, 3, 3, 1, 1, 0, 4))
    two <- rbind(sites, transform(sites, Run = "b", Count = 1))
    depth <- binding_depth(two)
    expect_equal(sort(unique(as.character(depth$Run))), c("a", "b"))
    expect_equal(max(depth$Sites[depth$Run == "b"]), 2)
})

test_that("the binding site plot sums over the primers, counting from 1", {
    data(Ippolito, envir = environment())
    templates <- assign_binding_regions(template.df, regions = c(1, 150))
    primer.df <- evaluated(primer.df, templates, settings)
    plot <- plot_primer_binding_regions(primer.df, templates)
    depth <- plot$data
    expect_named(depth, c("Run", "Position", "Sites"))
    # positions of the templates start at 1; no more sites than primers times
    # templates at any position
    expect_true(min(depth$Position) >= 1)
    expect_true(max(depth$Sites) <= nrow(primer.df) * nrow(templates))
    # all sites lie in the binding region, 1 to 150
    expect_true(all(depth$Sites[depth$Position > 150] == 0))
    zones <- plot$layers[[1]]$data
    expect_equal(zones$xmin, 0.5)
    expect_equal(zones$xmax, 150.5)
    regions <- unlist(lapply(plot$layers, function(l) l$data$Region))
    expect_false(any(grepl("Amplification", regions)))
    render(plot)
    from.end <- plot_primer_binding_regions(primer.df, templates,
        relation = "rev", direction = "fw")
    render(from.end)
    # the set has only forward primers
    none <- function() {
        plot_primer_binding_regions(primer.df, templates, direction = "rev")
    }
    expect_message(expect_null(none()), "no binding sites of rev")
})

test_that("forward and reverse primers get a panel each, counted from 1", {
    data(Enterovirus_A71_VP1, envir = environment())
    templates <- Enterovirus_A71_VP1[1:40, ]
    settings <- suppressMessages(read_settings("A_Taq_PCR_design"))
    design <- function() {
        design_primers(templates, "both", settings, required.cvg = 0.9,
            max.degen = 4, max.primers = 0)
    }
    designed <- suppressWarnings(suppressMessages(design()))
    primers <- evaluated(designed$opti, templates, settings)
    expect_setequal(primers$Direction, c("fw", "rev"))
    both <- plot_primer_binding_regions(primers, templates)
    expect_equal(levels(both$data$Run), c("Forward primers", "Reverse primers"))
    expect_true(min(both$data$Position) >= 1)
    render(both)
})

test_that("position ticks start at 1", {
    for (limits in list(c(0.5, 150.5), c(1, 5), c(0.5, 800.5))) {
        ticks <- position_breaks(limits)
        expect_equal(ticks[1], 1)
        expect_false(is.unsorted(ticks, strictly = TRUE))
        expect_true(all(ticks == round(ticks)))
        # the second tick is not squeezed against the first
        if (length(ticks) > 2) {
            expect_gte(ticks[2] - 1, (ticks[3] - ticks[2]) / 3)
        }
    }
    expect_equal(position_breaks(c(0.5, 150.5))[2], 20)
})

test_that("the fulfillment plot has one tile per primer and constraint", {
    data(Ippolito, envir = environment())
    primer.df <- evaluated(primer.df, template.df, settings)
    show <- function(p.vals) {
        plot <- plot_constraint_fulfillment(primer.df, settings,
            plot.p.vals = p.vals)
        plot
    }
    plot <- show(FALSE)
    data <- plot$data
    expect_equal(nrow(data), nlevels(data$ID) * nlevels(data$Constraint))
    expect_equal(nlevels(data$ID), nrow(primer.df))
    expect_true(all(data$Outcome %in% c("Passed", "Failed")))
    expect_equal(plot$labels$title, "Primer quality control")
    expect_null(plot$labels$caption)
    # the p-value is in the caption, not in the title
    with.p <- show(TRUE)
    expect_equal(with.p$labels$title, "Primer quality control")
    expect_match(with.p$labels$caption, "Fisher.*p = ")
    render(plot)
})

test_that("the Tm spread of the set is not a column of the primers", {
    data(Ippolito, envir = environment())
    primer.df <- evaluated(primer.df, template.df, settings)
    show <- function() {
        plot_constraint_fulfillment(primer.df, settings, plot.p.vals = FALSE)
    }
    plot <- suppressWarnings(show())
    expect_false("melting_temp_diff" %in% levels(plot$data$Constraint))
    expect_true("melting_temp_range" %in% levels(plot$data$Constraint))
    expect_null(plot$labels$caption)
})

test_that("failed tiles are shaded by the distance past the limit", {
    outcome <- c("Passed", rep("Failed", 5), "Passed")
    shade <- deviation_shade(outcome, c(0, 0.05, -0.2, 0.4, -1, NA, 0.9))
    wanted <- c("Passed", "up to 10%", "10-25%", "25-50%", "over 50%",
        "up to 10%", "Passed")
    expect_equal(as.character(shade), wanted)
    expect_equal(levels(shade), names(deviation_colors()))
    expect_equal(names(deviation_text_colors()), names(deviation_colors()))
    expect_equal(format_deviation(c(-0.234, 0.08, 0.001, 25, NA)),
        c("−23%", "+8%", "<1%", ">+999%", ""))
})

test_that("the fulfillment plot gives each failed tile its deviation", {
    data(Ippolito, envir = environment())
    primer.df <- evaluated(primer.df, template.df, settings)
    show <- function(deviation) {
        plot_constraint_fulfillment(primer.df, settings, plot.p.vals = FALSE,
            deviation = deviation)
    }
    data <- suppressWarnings(show(TRUE))$data
    failed <- data$Outcome == "Failed"
    expect_true(any(failed))
    # a tile is shaded as failed exactly if it failed
    expect_equal(data$Shade != "Passed", failed)
    # the deviations agree with the deviation plot
    ref <- get_constraint_deviation_data(primer.df, constraints(settings))
    ref <- stats::setNames(ref$Deviation,
        paste(ref$ID, ref$Constraint))
    some <- data[failed & !is.na(data$Deviation), ][1, ]
    key <- paste(primer.df$ID[match(some$ID, short_ids(primer.df$ID))],
        some$Constraint)
    expect_equal(some$Deviation, unname(ref[key]))
    expect_true(all(data$Text[!failed] == ""))
    plain <- suppressWarnings(show(FALSE))$data
    expect_false("Shade" %in% names(plain))
})

test_that("the comparison of sets is a matrix of constraints and sets", {
    data(Comparison, envir = environment())
    sel <- c(1, 5, 12)
    check <- function(i) {
        check_constraints(primer.data[[i]], template.data[[i]], settings)
    }
    sets <- suppressWarnings(suppressMessages(lapply(sel, check)))
    show <- function(...) {
        suppressWarnings(plot_constraint_fulfillment(sets, settings, ...))
    }
    plot <- show()
    cells <- plot$data
    runs <- vapply(sets, function(x) x$Run[1], "")
    expect_setequal(levels(cells$Run), runs)
    # one cell for every set and row, the ratios are shares
    expect_equal(nrow(cells), length(runs) * nlevels(cells$Label))
    expect_true(all(cells$Ratio >= 0 & cells$Ratio <= 1))
    expect_false("Tm spread" %in% levels(cells$Label))
    # the last row is the share of primers that pass every constraint, and
    # it can not exceed the share for any single constraint
    overall <- cells[cells$Label == "All constraints", ]
    expect_equal(as.character(overall$Part), rep("Overall", length(runs)))
    for (run in runs) {
        mine <- cells[cells$Run == run, ]
        top <- mine$Ratio[mine$Label == "All constraints"]
        expect_true(top <= min(mine$Ratio) + 1e-9)
    }
    # the sets with most primers passing everything come first
    expect_false(is.unsorted(rev(overall$Ratio[order(overall$Run)])))
    # the hardest constraint is on top
    single <- cells[cells$Part == "Constraints", ]
    mean.ratio <- tapply(single$Ratio, as.character(single$Label), mean)
    shown <- rev(levels(single$Label))
    shown <- shown[shown %in% names(mean.ratio)]
    expect_false(is.unsorted(mean.ratio[shown]))
    # highlighted sets get an outline, an unknown one a warning
    marked <- show(highlight.set = runs[1])
    expect_gt(length(marked$layers), length(plot$layers))
    unknown <- function() {
        plot_constraint_fulfillment(sets, settings, highlight.set = "nothing")
    }
    expect_warning(suppressWarnings(unknown(), classes = "deprecatedWarning"),
        "not available")
    ggplot2::ggplot_build(plot)
})

test_that("the value plot marks the values outside the allowed range", {
    long <- data.frame(ID = paste0("p", 1:6), Run = rep(c("a", "b"), each = 3),
        Constraint = "gc_ratio", Value = c(0.3, 0.5, 0.55, 0.45, 0.7, NA),
        Direction = "Forward", stringsAsFactors = FALSE)
    limits <- list(gc_ratio = c(min = 0.4, max = 0.6))
    plot <- constraint_value_plot(long, limits)
    data <- plot$data
    # values that are not there are not drawn
    expect_equal(nrow(data), 5)
    outside <- as.character(data$Allowed) == "Outside"
    expect_equal(data$Value[outside], c(0.3, 0.7))
    expect_equal(levels(data$Run), c("b", "a"))
    expect_equal(nlevels(data$Panel), 1)
    # the allowed range is a band in the panel
    band <- plot$layers[[1]]$data
    expect_equal(c(band$lo, band$hi), c(0.4, 0.6))
    # a one-sided limit extends the band to the edge
    one <- constraint_value_plot(long, list(gc_ratio = c(min = 0.4)))
    expect_equal(one$layers[[1]]$data$hi, Inf)
    expect_null(constraint_value_plot(long[0, ], limits))
    # highlighted sets are drawn in bold
    marked <- constraint_value_plot(long, limits, highlight.set = "a")
    expect_equal(marked$theme$axis.text.y$face, c("plain", "bold"))
    # one set has no labels, also with a highlight
    alone <- constraint_value_plot(long[long$Run == "a", ], limits,
        highlight.set = "a")
    expect_s3_class(alone$theme$axis.text.y, "element_blank")
    ggplot2::ggplot_build(plot)
})

test_that("values are taken from the columns of the direction of the primer", {
    df <- data.frame(ID = c("f", "r"), Run = "s", Forward = c("ACGT", ""),
        Reverse = c("", "ACGT"), Tm_C_fw = c(60, NA), Tm_C_rev = c(NA, 62),
        stringsAsFactors = FALSE)
    columns <- list(melting_temp_range = c("Tm_C_fw", "Tm_C_rev"))
    long <- constraint_long(df, columns)
    expect_equal(long$ID, c("f", "r"))
    expect_equal(long$Value, c(60, 62))
    expect_equal(long$Direction, c("Forward", "Reverse"))
    expect_equal(constraint_axis_labels(c("gc_ratio", "some_new_one")),
        c("GC content (fraction of bases)", "some new one"))
    expect_equal(without_set_property(c("gc_ratio", "melting_temp_diff")),
        "gc_ratio")
    expect_equal(without_set_property("melting_temp_diff"),
        "melting_temp_diff")
})

test_that("plot_constraint shows one panel per property, for one set or many", {
    data(Ippolito, envir = environment())
    primer.df <- evaluated(primer.df, template.df, settings)
    ids <- c("gc_ratio", "melting_temp_range")
    one <- plot_constraint(primer.df, settings, ids)
    expect_equal(nlevels(one$data$Panel), 2)
    expect_equal(nrow(one$data), 2 * nrow(primer.df))
    data(Comparison, envir = environment())
    check <- function(i) {
        check_constraints(primer.data[[i]], template.data[[i]], settings)
    }
    sets <- suppressWarnings(suppressMessages(lapply(c(1, 5), check)))
    many <- plot_constraint(sets, settings, ids)
    expect_equal(nlevels(many$data$Run), 2)
    # the panels follow the order of the settings
    every <- names(constraints(settings))
    all.panels <- plot_constraint(primer.df, settings, every)$data$Panel
    wanted <- constraint_axis_labels(setdiff(every, "melting_temp_diff"))
    expect_equal(levels(all.panels), wanted[wanted %in% levels(all.panels)])
    render(one)
    render(many)
})

test_that("the subset plot shows the coverage that each primer adds", {
    data(Ippolito, envir = environment())
    primer.df <- evaluated(primer.df, template.df, settings)
    pick <- function() subset_primer_set(primer.df, template.df, k = 1)
    subsets <- suppressWarnings(suppressMessages(pick()))
    steps <- subset_steps(subsets, template.df)
    expect_equal(nrow(steps), length(subsets))
    # each bar starts where the one before ended, and nothing is lost
    expect_equal(steps$From[-1], steps$To[-nrow(steps)])
    expect_equal(steps$From[1], 0)
    expect_false(is.unsorted(steps$To))
    expect_equal(steps$To, vapply(subsets, function(x) {
        as.numeric(get_cvg_ratio(x, template.df))
    }, numeric(1)))
    expect_equal(steps$Total, paste0(round(steps$To * 100), "%"))
    expect_equal(length(unique(steps$Label)), nrow(steps))
    show <- function() plot_primer_subsets(subsets, template.df)
    plot <- suppressWarnings(show())
    expect_equal(plot$data, steps)
    expect_match(plot$labels$title, "Amplification gained")
    render(plot)
})

test_that("the subset plot of forward-reverse pairs counts pairs", {
    data(Lassa_virus, envir = environment())
    settings <- suppressWarnings(suppressMessages(
        read_settings(example_file("Lassa_virus_settings.xml"))))
    primers <- suppressMessages(
        read_primers(example_file("Lassa_virus_primers.fasta")))
    checked <- suppressWarnings(suppressMessages(
        check_constraints(primers, Lassa_virus, settings)))
    subsets <- suppressWarnings(suppressMessages(
        subset_primer_set(checked, Lassa_virus, k = 1)))
    steps <- subset_steps(subsets[1:5], Lassa_virus)
    expect_true(attr(steps, "pairs"))
    # the steps are named by the number of pairs, which swaps do not change
    expect_equal(steps$Label, as.character(1:5))
    expect_false(is.unsorted(steps$To))
    plot <- suppressWarnings(plot_primer_subsets(subsets[1:5], Lassa_virus))
    expect_match(plot$labels$x, "pairs")
    expect_match(plot$labels$title, "detected")
    render(plot)
})

test_that("labels are placed without overlap and inside the plot", {
    x <- c(1, 1.1, 1.2, 5, 9)
    y <- c(0.5, 0.52, 0.5, 0.9, 0.1)
    labels <- c("alpha_one", "beta_two", "gamma_three", "delta", "eps")
    spots <- place_labels(x, y, labels, c(0, 10), c(0, 1))
    expect_equal(nrow(spots), 5)
    placed <- !is.na(spots$lx)
    expect_true(sum(placed) >= 3)
    box <- spots[placed, c("x0", "y0", "x1", "y1")]
    expect_true(all(box >= -1e-9 & box <= 1 + 1e-9))
    apart <- function(a, b) {
        box$x1[a] <= box$x0[b] || box$x1[b] <= box$x0[a] ||
            box$y1[a] <= box$y0[b] || box$y1[b] <= box$y0[a]
    }
    pairs <- t(utils::combn(nrow(box), 2))
    expect_true(all(apply(pairs, 1, function(i) apart(i[1], i[2]))))
    # a single point is placed next to it
    one <- place_labels(2, 0.5, "x", c(0, 10), c(0, 1))
    expect_false(one$far)
    expect_equal(one$hjust, 0)
})

test_that("a set is dominated if another has fewer primers and more cvg", {
    size <- c(5, 3, 8, 3, 6)
    cvg <- c(0.5, 0.6, 0.9, 0.6, 0.4)
    expect_equal(is_dominated(size, cvg), c(TRUE, FALSE, FALSE, FALSE, TRUE))
})

test_that("the set size plot has a point for each set, colored by passing", {
    data(Comparison, envir = environment())
    sel <- c(1, 5, 12)
    check <- function(i) {
        check_constraints(primer.data[[i]], template.data[[i]], settings)
    }
    sets <- suppressWarnings(suppressMessages(lapply(sel, check)))
    plot <- plot_cvg_vs_set_size(sets, template.data[sel])
    expect_equal(nrow(plot$data), 3)
    expect_equal(plot$data$Set_Size, vapply(sets, nrow, 1L))
    expect_true(all(plot$data$Passing >= 0 & plot$data$Passing <= 1))
    expect_equal(plot$data$Passing, vapply(sets, share_passing_all, 1))
    expect_true(all(plot$data$Passing <= 1))
    expect_null(plot$labels$caption)
    marked <- plot_cvg_vs_set_size(sets, template.data[sel],
        highlight.set = plot$data$Run[1])
    expect_gt(length(marked$layers), length(plot$layers))
    plain <- plot_cvg_vs_set_size(sets, template.data[sel],
        show.labels = FALSE)
    expect_lt(length(plain$layers), length(plot$layers))
    render(plot)
})

test_that("the template comparison has a cell for each set and group", {
    data(Comparison, envir = environment())
    sel <- c(1, 5, 12)
    check <- function(i) {
        check_constraints(primer.data[[i]], template.data[[i]], settings)
    }
    sets <- suppressWarnings(suppressMessages(lapply(sel, check)))
    templates <- template.data[sel]
    plot <- plot_template_cvg(sets, templates)
    cells <- plot$data
    runs <- vapply(sets, function(x) x$Run[1], "")
    expect_setequal(levels(cells$Run), runs)
    expect_true(all(cells$Ratio >= 0 & cells$Ratio <= 1))
    expect_true(all(cells$Covered <= cells$Available))
    # the overall row of a set is its coverage over all templates
    overall <- cells[cells$Group == "All templates", ]
    expect_equal(nrow(overall), length(runs))
    for (i in seq_along(sets)) {
        stats <- get_cvg_stats(sets[[i]], templates[[i]])
        total <- stats[stats$Group == "Total", ]
        mine <- overall[overall$Run == runs[i], ]
        expect_equal(mine$Ratio, total$primer_coverage / total$N)
        # every group of the set is a cell of it
        groups <- setdiff(as.character(stats$Group), "Total")
        shown <- as.character(cells$Group[cells$Run == runs[i]])
        expect_true(all(groups %in% shown))
    }
    # the set that amplifies most comes first
    expect_false(is.unsorted(rev(overall$Ratio[order(overall$Run)])))
    expect_equal(as.character(overall$Part), rep("Overall", length(runs)))
    marked <- plot_template_cvg(sets, templates, highlight.set = runs[1])
    expect_gt(length(marked$layers), length(plot$layers))
    expect_warning(plot_template_cvg(sets, templates, highlight.set = "x"),
        "not available")
    render(plot)
})
