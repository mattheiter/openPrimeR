#' Sets That Another Set Beats
#'
#' A set is dominated if another set has at most as many primers and
#' amplifies at least as much, and is better in one of the two.
#'
#' @param size,coverage Numbers of primers and amplification of the sets.
#' @return A logical for each set.
#' @keywords internal
is_dominated <- function(size, coverage) {
    vapply(seq_along(size), function(i) {
        better <- size <= size[i] & coverage >= coverage[i] &
            (size < size[i] | coverage > coverage[i])
        any(better)
    }, logical(1))
}

#' Share of the Primers that Fulfill All Constraints
#'
#' @param primers A \code{Primers} object with evaluated constraints.
#' @return The share of primers whose evaluated constraints (except for the
#' melting temperature spread of the set) are all fulfilled, \code{NA} without
#' an evaluation.
#' @keywords internal
share_passing_all <- function(primers) {
    if (nrow(primers) == 0) {
        return(NA_real_)
    }
    flags <- asS3(with_eval_flags(primers))
    cols <- setdiff(grep("^EVAL_", colnames(flags), value = TRUE),
        "EVAL_melting_temp_diff")
    if (length(cols) == 0) {
        return(NA_real_)
    }
    # a missing flag is not a pass
    mean(apply(flags[, cols, drop = FALSE], 1, function(x) all(x %in% TRUE)))
}

#' Plot the Coverage against the Size of Primer Sets
#'
#' Plots the coverage ratios of primer sets against their sizes.
#'
#' @param primer.data List with objects of class \code{Primers} containing
#' the primer sets that are to be compared.
#' @param template.data List with objects of class \code{Templates} containing
#' the templates corresponding to \code{primer.data}, or one \code{Templates}
#' object for all sets.
#' @param show.labels Whether the identifiers of the primer sets
#' should be annotated in the plot. The default is \code{TRUE}.
#' @param highlight.set A character vector providing the identifiers
#' of primer sets to highlight. By default, \code{highlight.set} is \code{NULL}
#' such that no highlighting takes place.
#' @rdname plot_cvg_vs_set_size
#' @name plot_cvg_vs_set_size
#' @aliases plot_cvg_vs_set_size
#' @return \code{plot_cvg_vs_set_size} returns a plot of coverage vs set size.
#' @export
#' @examples
#' 
#' # Plot coverage vs primer set size
#' data(Comparison)
#' primer.data <- Comparison$primers
#' template.data <- Comparison$templates
#' settings <- Comparison$settings
#' template.data <- template.data[1:5]
#' primer.data <- Map(check_constraints, primer.data[1:5], template.data,
#'                    MoreArgs = list(settings = settings))
#' p <- plot_cvg_vs_set_size(primer.data, template.data)
plot_cvg_vs_set_size <- function(primer.data, template.data, show.labels = TRUE, highlight.set = NULL) {
    require_packages("ggplot2", "plotting")
    shared <- share_templates(primer.data, template.data)
    primer.data <- without_partners(shared$primers)
    template.data <- shared$templates
    if (length(primer.data) == 0 || length(template.data) == 0) {
        return(NULL)
    }
    # check type of primer and template data
    template.classes <- vapply(template.data, function(x) class(x)[1], character(1))
    primer.classes <- vapply(primer.data, function(x) class(x)[1], character(1))
    if (any(template.classes != "Templates") || any(primer.classes != "Primers")) {
        stop("Check types of primers/templates.")
    }
    cvg <- vapply(seq_along(primer.data), function(x) {
        as.numeric(get_cvg_ratio(primer.data[[x]], template.data[[x]]))
    }, numeric(1))
    set.size <- vapply(primer.data, nrow, integer(1))
    set.names <- get_run_names(primer.data)
    plot.df <- data.frame(Run = set.names, Coverage = cvg, Set_Size = set.size,
        Passing = vapply(primer.data, share_passing_all, numeric(1)),
        stringsAsFactors = FALSE)
    if (length(highlight.set) != 0) {
        # check whether highlight set is specified correctly
        m <- match(highlight.set, plot.df$Run)
        na.idx <- which(is.na(m))
        if (length(na.idx) != 0) {
            msg <- paste("Highlight set not available in data:",
                paste(highlight.set[na.idx], collapse = ","))
            warning(msg)
            highlight.set <- highlight.set[!is.na(m)]
        }
    }
    xlim <- range(plot.df$Set_Size) + c(-0.5, 0.5) * max(1, diff(range(
        plot.df$Set_Size))) * 0.25
    xlim[1] <- max(0, xlim[1])
    ylim <- c(-0.04, 1.06)
    p <- ggplot2::ggplot(plot.df, ggplot2::aes(x = .data[["Set_Size"]],
        y = .data[["Coverage"]]))
    if (length(highlight.set) != 0) {
        ring <- plot.df[plot.df$Run %in% highlight.set, ]
        p <- p + ggplot2::geom_point(data = ring, size = 7, shape = 1,
            stroke = 1.2, colour = "black")
    }
    p <- p + ggplot2::geom_point(ggplot2::aes(fill = .data[["Passing"]]),
        shape = 21, size = 4.5, colour = "grey35", stroke = 0.6)
    p <- p + ggplot2::scale_fill_gradient(low = "#DCEBF7", high = "#08306B",
        limits = c(0, 1), labels = percent_labels, na.value = "grey70",
        name = "Primers passing\nall constraints",
        guide = ggplot2::guide_colourbar(barheight = 6, barwidth = 0.7))
    if (show.labels) {
        # the best trade-offs are labelled first, then the others by their
        # amplification
        front <- !is_dominated(plot.df$Set_Size, plot.df$Coverage)
        o <- order(!front, -plot.df$Coverage, plot.df$Set_Size, plot.df$Run,
            method = "radix")
        spots <- place_labels(plot.df$Set_Size[o], plot.df$Coverage[o],
            plot.df$Run[o], xlim, ylim)
        spots$Run <- plot.df$Run[o]
        spots$x <- plot.df$Set_Size[o]
        spots$y <- plot.df$Coverage[o]
        spots <- spots[!is.na(spots$lx), ]
        # a label away from its point gets a line to it
        away <- spots[spots$far, ]
        if (nrow(away) > 0) {
            p <- p + ggplot2::geom_segment(data = away, ggplot2::aes(
                x = .data[["x"]], y = .data[["y"]], xend = .data[["lx"]],
                yend = .data[["ly"]]), colour = "grey60", linewidth = 0.3,
                inherit.aes = FALSE)
        }
        p <- p + ggplot2::geom_text(data = spots, ggplot2::aes(
            x = .data[["lx"]], y = .data[["ly"]], label = .data[["Run"]],
            hjust = .data[["hjust"]], vjust = .data[["vjust"]]),
            size = 3, colour = "grey10", inherit.aes = FALSE)
    }
    p <- p + ggplot2::scale_y_continuous(labels = percent_labels,
        breaks = seq(0, 1, 0.25), limits = ylim,
        expand = ggplot2::expansion(0)) +
        ggplot2::scale_x_continuous(
            breaks = function(x) unique(as.integer(pretty(x))), limits = xlim,
            expand = ggplot2::expansion(0)) +
        ggplot2::labs(title = "Amplification versus set size",
            subtitle = paste("Sets at the top left amplify many templates",
                "with few primers"),
            x = "Number of primers", y = "Templates amplified") +
        theme_openprimer() +
        ggplot2::theme(legend.position = "right")
    return(p)
}

#' @rdname Plots
#' @name Plots
#' @aliases plot_penalty_vs_set_size
#' @return \code{plot_penalty_vs_set_size} returns a plot of constraint penalties
#' vs primer set sizes.
#' @export
plot_penalty_vs_set_size <- function(primer.data, settings, 
        active.constraints = names(constraints(settings)), alpha = 0) {
    require_packages("ggplot2", "plotting")
    deprecate_v2("'plot_penalty_vs_set_size'", paste("Use",
        "plot_cvg_vs_set_size() and plot_constraint_fulfillment() to compare",
        "the sets."))
    if (length(primer.data) == 0) {
        return(NULL)
    }
    primer.data <- without_partners(primer.data)
    # check types
    primer.classes <- vapply(primer.data, function(x) class(x)[1], character(1))
    if (any(primer.classes != "Primers")) {
        stop("Ensure that 'primer.data' is a list of 'Primers' objects.")
    }
    set.size <- unlist(lapply(primer.data, function(primer.df) rep(nrow(primer.df), nrow(primer.df))))
    penalty.data <- lapply(primer.data, function(primer.df) score_primers(primer.df, settings, active.constraints = active.constraints, alpha = alpha))
    penalties <- unlist(lapply(penalty.data, function(x) x$Penalty))
    run.names <- get_run_names(primer.data)
    run.names <- unlist(lapply(seq_along(run.names), function(x) rep(run.names[x], nrow(primer.data[[x]]))))
    plot.df <- data.frame("Run" = run.names, "Penalty" = penalties, "Set_Size" = set.size)
    title <- "Penalty vs set size"
    pal <- getOption("openPrimeR.plot_colors")["Run"] # the RColorBrewer palette to use
    colors <- colorRampPalette(brewer_colors(8, pal))(length(unique(plot.df[, "Run"])))
    # determine rate of constraint fulfillment:
    p <- ggplot2::ggplot(plot.df, ggplot2::aes(x = .data[["Set_Size"]], y = .data[["Penalty"]], fill = .data[["Run"]], group = .data[["Run"]])) + 
        ggplot2::geom_boxplot() + 
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5)) +
        ggplot2::xlab("Number of primers") +
        ggplot2::ggtitle(title) +
        # only show integer values
        ggplot2::scale_x_continuous(breaks = function(x) unique(as.integer(pretty(x)))) +
        ggplot2::scale_fill_manual(values = colors)
   return(p)
}

#' Primer Binding Region Data
#'
#' Collects all data concerning primer binding regions.
#'
#' @param primer.df Primer data frame.
#' @param template.df Template data frame.
#' @param direction Primer direction
#' @param group The groups for which binding data shall be retrieved.
#' @param relation Binding region data relative to forward/reverse binding region?
#' @param coordinates \code{region}: positions relative to the end of the binding
#' region; \code{template}: positions in the template, starting at 1.
#' @return Data frame with primer binding data.
#' @keywords internal
primer_binding_regions_data <- function(primer.df, template.df, 
    direction = c("both", "fw", "rev"), group = NULL, relation = c("fw", "rev"),
    coordinates = c("region", "template")) {
    coordinates <- match.arg(coordinates)
    if (length(relation) == 0) {
        stop("Please provide the 'relation' arg.")
    }
    relation <- match.arg(relation)
    if (length(direction) == 0) {
        stop("Please provide the 'direction' arg.")
    }
    direction <- match.arg(direction)
    if (length(primer.df) == 0 || nrow(primer.df) == 0) {
        return(NULL)
    }
    if (!"primer_coverage" %in% colnames(primer.df)) {
        stop(primer.df$Run[1], ": the primer coverage is not computed. Run ",
            "check_constraints(primers, templates, settings) first.", call. = FALSE)
    }
    if (!is.null(group) && !"all" %in% group) { # select template subset
        idx <- which(template.df$Group %in% group)
        template.df <- template.df[idx,]
    }
    sites <- mismatch_sites(primer.df, template.df)
    if (!is.null(sites)) {
        return(binding_regions_from_sites(sites, primer.df, template.df,
            direction, relation, coordinates))
    }
    stop(primer.df$Run[1], ": the primer coverage is not computed. Run ",
            "check_constraints(primers, templates, settings) first.", call. = FALSE)
}

#' Integer Codes of Groups in the Order of plyr.
#'
#' @param x A vector.
#' @return Integers that order the values as \code{plyr} orders groups: by the
#' levels of a factor, else by the sorted values (byte order, so that the result does not depend on the locale).
#' @keywords internal
group_codes <- function(x) {
    if (is.factor(x)) {
        return(as.integer(addNA(x, ifany = TRUE)))
    }
    match(x, sort(unique(x), method = "radix"))
}

#' Tells Whether a Primer Set Covers Nothing.
#'
#' Plots of binding events have nothing to show for a set without any binding
#' event. The plot functions say so and return \code{NULL}.
#'
#' @param primers A \code{Primers} object with evaluated coverage.
#' @return \code{TRUE} if no primer covers a template; a message is shown.
#' @keywords internal
covers_nothing <- function(primers) {
    ev <- evaluation_if_possible(primers)
    nothing <- FALSE
    if (!is.null(ev)) {
        nothing <- !any(ev$templates$covered)
    } else if ("Covered_Seqs" %in% names(primers)) {
        # a saved object of version 1
        x <- as.character(primers$Covered_Seqs)
        nothing <- !any(!is.na(x) & nzchar(x))
    }
    if (nothing) {
        say("No primer covers a template with these settings, ",
            "so there is nothing to plot. Check the allowed binding region ",
            "and the number of allowed mismatches.")
    }
    nothing
}

#' Events Summarized per Combination of Keys.
#'
#' One row for every combination of the key columns, with the values that the
#' events of the combination take, ordered by the keys. This is what
#' \code{ddply(df, keys, summarize, Position = unique(...), ...)} returned.
#'
#' @param df A data frame of events as of \code{prepare_mm_plot}.
#' @param keys Names of the key columns.
#' @param values Names of the value columns.
#' @return A data frame of the keys, \code{Position} and
#' \code{Number_of_mismatches}.
#' @keywords internal
mm_summary <- function(df, keys, values = c("Position_3terminus",
    "Number_of_mismatches")) {
    combine <- function(codes) {
        Reduce(function(a, b) a * (max(b, 0) + 1) + b, codes)
    }
    if (NROW(df) == 0) {
        # no events: the columns without rows
        out <- data.frame(matrix(nrow = 0, ncol = length(keys) +
            length(values)))
        names(out) <- sub("Position_3terminus", "Position",
            c(keys, values))
        return(out)
    }
    key.code <- combine(lapply(df[keys], group_codes))
    value.code <- lapply(df[values], function(v) match(v, unique(v)))
    first <- !duplicated(combine(c(list(key.code), value.code)))
    out <- df[first, c(keys, values), drop = FALSE]
    out <- out[order(key.code[first]), , drop = FALSE]
    colnames(out)[colnames(out) == "Position_3terminus"] <- "Position"
    rownames(out) <- NULL
    out
}

#' Data Preparation for Mismatch Plot.
#'
#' @param primer.df A \code{Primers} object.
#' @param template.df A \code{Templates} object.
#' @return A data frame with the binding sites of the primers on the templates
#' (see \code{mismatch_sites}), or \code{NULL} without an evaluation.
#' @keywords internal
prepare_mm_plot <- function(primer.df, template.df) {
    mismatch_sites(primer.df, template.df)
}
prepare_template_cvg_data <- function(df, mode.directionality) {
    # df: coverage for one coverage type
    # select individual binding mode per primer-template pair instead of the representation per individual mismatch
    #########
    ddf <- mm_summary(df, c("Primer", "Direction", "Template", "Group"))
    ##########################
    # take the minium number of mismatches binding mode per direction 
    codes <- list(group_codes(ddf$Template), group_codes(ddf$Direction))
    o <- order(codes[[1]], codes[[2]], ddf$Number_of_mismatches)
    dff <- ddf[o, , drop = FALSE]
    dff <- dff[!duplicated(cbind(codes[[1]][o], codes[[2]][o])), , drop = FALSE]
    # if mode.directionality is "both" -> retain only templates where we have coverage from a fw AND a rev primer
    if (mode.directionality == "both") {
        # for individual primers, require coverage by fw & rev primers:
        dir.count <- tapply(dff$Direction, dff$Template, function(x) length(unique(x)))
        # remove all template coverage events where we don't have two primers covering the template
        rm.template.id <- setdiff(names(dir.count)[dir.count <= 1], dff$Template[dff$Direction == "both"])
        m <- which(dff$Template %in% rm.template.id)
        if (length(m) != 0) {
            dff <- dff[-m,]
        }
    }
    # take the maximum number of mismatches per template over all directions
    # result is: max(min(fw), min(rev))
    o <- order(group_codes(dff$Template), -dff$Number_of_mismatches)
    dff <- dff[o, , drop = FALSE]
    dff <- dff[!duplicated(dff$Template), , drop = FALSE]
    rownames(dff) <- NULL
    return(dff)
}
#' Retrieval of Template Coverage Data.
#'
#' Determines the coverage of the templates for individual
#' allowed mismatch settings and coverage definitions.
#'
#' @param primer.df A \code{Primers} object.
#' @param template.df A \code{Templates} object.
#' @return Computes a data frame providing the coverage of the 
#' templates for the basic as well as expected (constrained) coverage.
#' @keywords internal
get_template_cvg_data <- function(primer.df, template.df) {
    mode.directionality <- get_analysis_mode(primer.df)
    full.df <- prepare_mm_plot(primer.df, template.df)
    # select only unique primer-template pairs with a certain number of mismatches
    unique.cvg.types <- unique(full.df$Coverage_Type)
    plot.data <- vector("list", length(unique.cvg.types))
    for (z in seq_along(unique.cvg.types)) {
        df <- full.df[full.df$Coverage_Type == unique.cvg.types[z],]    
        # select representative binding events for every template
        ddf <- prepare_template_cvg_data(df, mode.directionality)
         # if there's no mismatches, plot these primers with mismatch position @ position 0
        ddf[is.na(ddf$Position), "Position"] <- 0
        ddf$Status <- unique.cvg.types[z]
        plot.data[[z]] <- ddf
    }
    plot.df <- do.call(rbind, plot.data)
    return(plot.df)
}

#' @rdname AnalysisStats
#' @name AnalysisStats
#' @aliases get_cvg_stats_primer
#' @details
#' For \code{get_cvg_stats_primer}, the cells corresponding
#' to columns with numeric identifiers 
#' indicate the percentage of coverage events occurring
#' with a certain number of mismatches. For example
#' column \code{3} provides the number of coverage events
#' where there are exactly three mismatches between primers and templates.
#' The column \code{Group_Coverage} provides a listing
#' of the percentage of covered templates per group.
#'
#' @return \code{get_cvg_stats_primer} returns a list with the following entries. \code{cvg_per_nbr_mismatches} contains a data frame listing 
#' the number of binding events broken down according to the number
#' of expected mismatches between primers and templates.
#' \code{cvg_per_group} contains a data frame listing the the coverage
#' of individual primers per group of templates.
#'
#' @export
#' @examples
#' 
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- check_constraints(primer.df, template.df, settings)
#' # Determine coverage stats per primer
#' primer.cvg.stats <- get_cvg_stats_primer(primer.df, template.df)
get_cvg_stats_primer <- function(primer.df, template.df,
                                cvg.definition = c("constrained", "basic")) {
    if (!is(primer.df, "Primers")) {
        stop("'primer.df' should be a 'Primers' object.")
    }
    if (!is(template.df, "Templates")) {
        stop("'template.df' should be a 'Templates' object.")
    }
    primer.df <- without_partners(primer.df)
    cvg.definition <- coverage_definition(cvg.definition)
    full.df <- prepare_mm_plot(primer.df, template.df)
    # select only constrained cvg events
    full.df <- full.df[full.df$Coverage_Type == cvg.definition, ]
    df <- mm_summary(full.df, c("Primer", "Template", "Group"))
    if (length(df) == 0 || nrow(df) == 0) {
        # no stats available
        return(NULL)
    }
    mm.range <- seq(0, max(df$Number_of_mismatches))
    # create a matrix containing the coverage of every primer for every mismatch setting
    mm.stats <- matrix(rep(0, length(mm.range) * nrow(primer.df)), nrow = nrow(primer.df), ncol = length(mm.range))
    primer.row <- match(as.character(df$Primer), as.character(primer.df$ID))
    for (i in seq_along(mm.range)) {
        mm <- mm.range[i]
        sel <- df$Number_of_mismatches == mm
        # number of different templates of every primer
        pairs <- unique(cbind(primer.row[sel], match(df$Template[sel], df$Template)))
        mm.stats[, i] <- tabulate(pairs[, 1], nbins = nrow(primer.df))
    }
    ####
    # annotate coverage counts per mismatch number with percentages
    ####
    mm.stats.x <- mm.stats / rowSums(mm.stats)
    mm.stats.x[is.na(mm.stats.x)] <- 0
    for (i in seq_len(nrow(mm.stats))) {
        mm.stats[i, ] <- paste0(mm.stats[i,], " (", round(mm.stats.x[i,], 3) * 100, "%)")
    }
    mm.stats <- data.frame(mm.stats)
    colnames(mm.stats) <- mm.range
    mm.stats <- cbind("Primer" = primer.df$ID, mm.stats)
    ########
    # determine number of templates covered from each group
    ########
    pairs <- unique(df[, c("Primer", "Template", "Group")])
    counts <- as.data.frame(table(Primer = pairs$Primer, Group = pairs$Group), stringsAsFactors = FALSE)
    counts <- counts[counts$Freq > 0, , drop = FALSE]
    counts$Primer <- factor(counts$Primer, levels(df$Primer))
    count.df <- counts[order(as.integer(counts$Primer), group_codes(counts$Group)), , drop = FALSE]
    count.df <- data.frame(Primer = count.df$Primer, Group = count.df$Group,
                           Coverage = count.df$Freq, CoverageRatio = count.df$Freq)
    count.df$CoverageRatio <- count.df$CoverageRatio / unlist(lapply(count.df$Group, function(x) length(which(template.df$Group == x))))
    # create table entry: value + percentage
    count.df$TabEntry <- paste0(count.df$Coverage, " (", 
                            paste0(round(count.df$CoverageRatio * 100, 1), "%"), ")")
    # add percentages
    # order by factorlevels to ensure group order when using 'reshape'
    #print(count.df)
    cols <- c("Primer", "Group", "TabEntry")
    count.df <- count.df[order(count.df$Group), cols]
    # to wide format
    group.df <- reshape(count.df, idvar = "Primer", timevar = "Group", direction = "wide")
    colnames(group.df) <- gsub("TabEntry.", "", colnames(group.df), fixed = TRUE)
    # replace NA with 0
    group.df[is.na(group.df)] <- "0 (0%)"
    out <- list("cvg_per_nbr_mismatches" = mm.stats, "cvg_per_group" = group.df)
    return(out)
}
#' Steps of Nested Primer Subsets
#'
#' For each subset, the primers it has over the one before, and the
#' amplification (coverage) it reaches.
#'
#' @param primer.subsets A list of \code{Primers} objects of growing size.
#' @param template.df A \code{Templates} object.
#' @return A data frame with a row per subset: \code{Step}, \code{Label} (the
#' added primers), \code{From} and \code{To} (the coverage before and with
#' the subset) and \code{Total} (as text).
#' @keywords internal
subset_steps <- function(primer.subsets, template.df) {
    cvg <- vapply(primer.subsets, function(x) {
        as.numeric(get_cvg_ratio(x, template.df))
    }, numeric(1))
    ids <- lapply(primer.subsets, function(x) as.character(x$ID))
    added <- lapply(seq_along(ids), function(i) {
        if (i == 1) ids[[1]] else setdiff(ids[[i]], ids[[i - 1]])
    })
    short <- short_ids(unique(unlist(ids)))
    names(short) <- unique(unlist(ids))
    pairs <- subsets_are_pairs(primer.subsets)
    label <- vapply(added, function(x) {
        if (length(x) == 0) {
            "(none)"
        } else if (length(x) == 1) {
            short[[x]]
        } else {
            paste0(length(x), " primers")
        }
    }, character(1))
    if (pairs) {
        # the best subsets are not nested: a step may swap pairs, so the
        # step is named by the number of pairs, not by the pair it adds
        label <- as.character(vapply(primer.subsets, nrow, integer(1)))
    }
    steps <- data.frame(Step = seq_along(ids), Label = label,
        From = c(0, cvg[-length(cvg)]), To = cvg,
        Total = paste0(round(cvg * 100), "%"), stringsAsFactors = FALSE)
    attr(steps, "pairs") <- pairs
    steps
}

# Whether the primers of the subsets are forward-reverse pairs, as the subsets
# of a set with both directions are.
subsets_are_pairs <- function(primer.subsets) {
    all(vapply(primer.subsets, function(x) {
        nrow(x) > 0 && all(x$Direction == "both")
    }, logical(1)))
}

#' Plot the Coverage of the Subsets of a Primer Set
#'
#' Plots the coverage that the optimal subsets of a primer set reach, from
#' \code{\link{subset_primer_set}}.
#'
#' @param primer.subsets A list with optimal primer subsets, each of class
#' \code{Primers}. The \code{k}-th list entry should correspond to an object of
#' class \code{Primers}
#' representing the primer subset of size \code{k} whose coverage ratio
#' is the largest among all possible subsets of size \code{k}.
#' @param template.df An object of class \code{Templates} containing the
#' template sequences.
#' @param required.cvg The required coverage ratio.
#' The default is 100\%; this value is plotted as a horizontal line.
#' @rdname plot_primer_subsets
#' @name plot_primer_subsets
#' @aliases plot_primer_subsets
#' @details
#' The \code{primer.subsets} argument for \code{plot_primer_subsets} can be computed using
#' \code{\link{subset_primer_set}}. 
#' Each bar is the share of templates that a primer adds to the primers
#' before it; the top of a bar is the share that the subset up to this primer
#' amplifies. The target is indicated by a dashed line. For subsets of
#' forward-reverse pairs, the bars are labelled by the number of pairs and show
#' what the best subset of that size detects beyond the best subset of one
#' pair fewer (the subsets need not contain one another).
#' @return \code{plot_primer_subsets} plots the coverages of the primer subsets provided via \code{primer.subsets}.
#' @export
plot_primer_subsets <- function(primer.subsets, template.df, required.cvg = 1) {
    require_packages("ggplot2", "plotting")
                            
    if (length(primer.subsets) == 0) {
        return(NULL)
    }
    if (!all(vapply(primer.subsets, function(x) is(x, "Primers"), logical(1)))) {
        stop("All subsets should represent primer sets.")
    }
    if (!is(template.df, "Templates")) {
        stop("Please provide a valid template data frame.")
    }
    steps <- subset_steps(primer.subsets, template.df)
    k <- nrow(steps)
    titles <- list(title = "Amplification gained by each added primer",
        subtitle = paste("Each bar is the share of templates a primer",
            "adds to the primers before it"),
        x = "Primer added", y = "Templates amplified")
    if (isTRUE(attr(steps, "pairs"))) {
        titles <- list(title = "Templates detected by the best pairs",
            subtitle = "Each bar is what the best subset of this size adds",
            x = "Number of pairs", y = "Templates detected")
    }
    # the numbers of pairs are short; the names of primers are not
    long <- k > 6 && !isTRUE(attr(steps, "pairs"))
    state <- plot_state_colors()
    # the amplification of each subset is the top of its bar
    p <- ggplot2::ggplot(steps, ggplot2::aes(x = .data[["Step"]])) +
        ggplot2::geom_rect(ggplot2::aes(xmin = .data[["Step"]] - 0.38,
            xmax = .data[["Step"]] + 0.38, ymin = .data[["From"]],
            ymax = .data[["To"]]), fill = state[["covered"]]) +
        ggplot2::geom_segment(data = steps[-k, ], ggplot2::aes(
            x = .data[["Step"]] + 0.38, xend = .data[["Step"]] + 1 - 0.38,
            y = .data[["To"]], yend = .data[["To"]]), colour = "grey40",
            linewidth = 0.4) +
        ggplot2::geom_text(ggplot2::aes(y = .data[["To"]],
            label = .data[["Total"]]), vjust = -0.6, size = 3.3,
            colour = "grey10") +
        ggplot2::geom_hline(yintercept = required.cvg, linetype = 2,
            colour = "grey30") +
        ggplot2::annotate("text", x = 0.5, y = required.cvg, hjust = 0,
            vjust = -0.6, size = 3.3, colour = "grey30",
            label = paste0("Target: ", round(required.cvg * 100), "%")) +
        ggplot2::scale_x_continuous(breaks = steps$Step, labels = steps$Label,
            expand = ggplot2::expansion(add = 0.6)) +
        ggplot2::scale_y_continuous(labels = percent_labels,
            limits = c(0, max(1, required.cvg, steps$To) * 1.08),
            expand = ggplot2::expansion(mult = c(0, 0.02))) +
        ggplot2::labs(title = titles$title, subtitle = titles$subtitle,
            x = titles$x, y = titles$y) +
        theme_openprimer() +
        ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
            axis.text.x = ggplot2::element_text(angle = if (long) 45 else 0,
                hjust = if (long) 1 else 0.5))
    return(p)
}

#' Data for Primer Plot.
#'
#' Constructs a data frame containing information
#' about primer binding events.
#'
#' @param primer.df An object of class \code{Primers} containing
#' primers with evaluated primer coverage.
#' @param template.df An object of class \code{Templates} with template sequences
#' corresponding to \code{primer.df}.
#' @param identifier Identifiers of primers that are to be considered.
#' If \code{identifier} is set to \code{NULL} (the default), all primers are considered.
#' @param relation Compute binding positions relative to forward (\code{fw}) or reverse (\code{rev}) binding regions.
#' The default is "fw".
#' @return Data frame with primer binding data.
#' @keywords internal
get_plot_primer_data <- function(primer.df, template.df, identifier = NULL, relation = c("fw", "rev")) {
    if (!is(primer.df, "Primers")) {
        stop("Please input a valid primer data frame.")
    }
    if (!is(template.df, "Templates")) {
        stop("Please provide a valid template data frame.")
    }
    if (!"primer_coverage" %in% colnames(primer.df)) {
        stop(primer.df$Run[1], ": the primer coverage is not computed. Run ",
            "check_constraints(primers, templates, settings) first.", call. = FALSE)
    }
    if (is.null(identifier)) { # plot all primers
        identifier <- primer.df$Identifier
    }
    if (length(relation) == 0) {
        stop("Please provide the 'relation' arg.")
    }
    relation <- match.arg(relation)
    m <- match(identifier, primer.df$Identifier)  # determine primers to be plotted
    if (any(is.na(m))) {
        stop("Could not find specified identifiers.")
    }
    if (length(m) == 0 || all(is.na(identifier) | identifier == "")) {
        # nothing to plot
        return(NULL)
    }
    sites <- mismatch_sites(primer.df, template.df)
    if (!is.null(sites)) {
        return(plot_primer_data_from_sites(sites, primer.df[m, ], template.df,
            relation))
    }
    stop(primer.df$Run[1], ": the primer coverage is not computed. Run ",
            "check_constraints(primers, templates, settings) first.", call. = FALSE)
}

# The table of the primer plot, one row per sequence or primer with its
# positions, from the long table of the plot.
primer_plot_table <- function(plot.data) {
    cur.plot.df <- plot.data
    cur.plot.df$ID <- as.character(cur.plot.df$ID)
    rel.cols <- c("ID", "y", "Type", "x_start", "x_end", "x_start_rev",
        "x_end_rev")
    m <- melt(cur.plot.df[, rel.cols], id = c("y", "Type", "ID"))
    # remove NA entries
    na.idx <- which(is.na(m[, "value"]))
    if (length(na.idx) != 0) {
        m <- m[-na.idx, ]
    }
    # update types
    reverse <- m$variable == "x_start_rev" | m$variable == "x_end_rev"
    types <- ifelse(reverse, "Reverse Primer",
        ifelse(m$Type == "Primer", "Forward Primer", as.character(m$Type)))
    m$Type <- types
    m$variable <- ifelse(grepl("start", m$variable), "x_start", "x_end")
    dcast(m, ID + y + Type ~ variable)
}
#' @rdname Plots
#' @name Plots
#' @aliases plot_primer
#' @return \code{plot_primer} plots the primer binding sites in the templates.
#' @export
plot_primer <- function(primer.df, template.df, identifier = NULL, 
                        relation = c("fw", "rev"), 
                        region.names = c("Binding region", "Amplification region")) {
    deprecate_v2("'plot_primer'", paste("Use plot_primer_binding_regions(),",
        "which shows where the primers bind along the templates."))
    require_packages("ggplot2", "plotting")

    if (length(region.names) != 2) {
        stop("Need 2 region names.")
    }
    relation <- match.arg(relation)
    primer.df <- without_partners(primer.df)
    if (covers_nothing(primer.df)) {
        return(NULL)
    }
    template.df <- whole_regions(template.df)
    d <- get_plot_primer_data(primer.df, template.df, identifier = identifier, relation = relation)
    # region annotation:
    y.val <- 0.05 * nrow(d)
    y.ext <- min(10, y.val)
    ymin <- min(-y.ext, -3)
    ymax <- min(-1, -0.01 * nrow(d))
    region.df <- create_region_boxes(list(primer.df), list(template.df), relation, region.names, ymin, ymax, max(d$x_end, na.rm = TRUE))

    if (length(d) == 0 || nrow(d) == 0) {
        # nothing to plot
        return(NULL)
    }
    col <- c("Forward Primer" = brewer_colors(8, "Accent")[5], 
            "Reverse Primer" = "#0B4D46", 
            "Covered Sequence" = "black", 
            "Not-covered Sequence" = "grey70")
    m <- match(unique(d$Type), names(col))
    col <- col[m[which(!is.na(m))]]
    label.idx <- which(d$Type %in% c("Covered Sequence", "Not-covered Sequence"))
    label.idx.primer <- which(d$Type %in% c("Forward Primer", "Reverse Primer") & 
        !duplicated(d$y))
    label.idx <- c(label.idx, label.idx.primer)
    label.order <- order(d$y[label.idx])
    labels <- d$ID[label.idx][label.order]
    template.data <- d[d$Type %in% c("Covered Sequence", "Not-covered Sequence"), ]
    primer.data <- d[d$Type %in% c("Forward Primer", "Reverse Primer"), ]
    if (length(primer.data) == 0 || nrow(primer.data) == 0) {
        # no primers to plot
        return(NULL)
    }
    break.step.size <- 10
    lim.min <- min(d$x_start, na.rm = TRUE)
    lim.max <- max(d$x_end, na.rm = TRUE)
    ticks <- c(seq(lim.min, lim.max, break.step.size))
    # determine coverage count
    N.total <- length(which(!d$Type %in% c("Forward Primer", "Reverse Primer")))
    N.covered <- length(which(d$Type == "Covered Sequence"))
    N.p <- N.covered/N.total
    stat.text <- paste(N.covered, " of ", N.total, " (", round(N.p, 3) * 100, "%) seqs covered", 
        sep = "")
    title <- stat.text
    segment.size <- 1.5
    arrow.size <- 2
    # arrow angle needs to be a function of the number of coverage events -> the more events, the larger the angle: from 5 to 30
    # number of primers
    min.arrow.angle <- 30 # was 5 before, not necessary anymore
    max.arrow.angle <- 30
    arrow.angle <- max(min(0.5 * (nrow(primer.data) + nrow(template.data)), max.arrow.angle), min.arrow.angle)
    # arrow length should be scaled according to the x-extent of the plot
    x.extent <- max(template.data$x_end) - min(template.data$x_start)
    p.extent <- max(primer.data$x_end) - min(primer.data$x_start)
    arrow.length <- 80 * (p.extent / x.extent^2)
    x.ticks <- c(seq(floor(lim.min/10) * 10, floor(lim.max/10) * 10, break.step.size))
    x.labels <- x.ticks
    x.labels[x.labels > 0] <- paste0("+", x.labels[x.labels > 0])
    r.colors <- c("#e5f4ff", "#ffefe5")
    ggplot2::ggplot() + 
        # need show.legend = FALSE for the segment, otherwise arrow shows
        ggplot2::geom_segment(data = primer.data, show.legend = FALSE,
            lineend = "butt", linewidth = arrow.size,  
            ggplot2::aes(x = .data[["x_start"]], xend = .data[["x_end"]], y = .data[["y"]], 
                       yend = .data[["y"]], colour = .data[["Type"]]),
            arrow = grid::arrow(angle = arrow.angle, ends = "last", type = "closed")) + 
             ggplot2::geom_segment(data = template.data, 
                     ggplot2::aes(x = .data[["x_start"]], xend = .data[["x_end"]], 
                                y = .data[["y"]], yend = .data[["y"]], colour = .data[["Type"]]), 
                    lineend = "square", linewidth = segment.size) + 

        # x-axis rectangles to annotate binding/amplification region:
        ggplot2::geom_rect(data = region.df, 
            mapping = ggplot2::aes(xmin=.data[["xmin"]], xmax=.data[["xmax"]], 
                        ymin=.data[["ymin"]], ymax=.data[["ymax"]]), 
            fill = r.colors, alpha = 0.5,
            colour = "#3d3835", 
            linewidth = segment.size) +
        # text for region annotation
        ggplot2::geom_text(data=region.df, 
                  ggplot2::aes(x = .data[["xmin"]] +
                          (.data[["xmax"]] - .data[["xmin"]]) / 2,
                      y = .data[["ymin"]] +
                          (.data[["ymax"]] - .data[["ymin"]]) / 2,
                      label = .data[["Region"]]), 
                  size = 4) +
        ggplot2::ggtitle(title) + 
        ggplot2::xlab("Relative primer position") + 
        ggplot2::ylab("Sequence") + 
        ggplot2::scale_x_continuous(limits = c(lim.min, lim.max), 
                            breaks = x.ticks,
                            labels = x.labels) + 
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5)) +
        ggplot2::geom_vline(data = region.df, ggplot2::aes(xintercept = .data[["RelStartPosition"]]), colour = "red") + # start of binding region
        ggplot2::geom_vline(xintercept = -1, colour = "red") + 
        #scale_y_continuous(limits = c(1, max(d$y, na.rm = TRUE)), 
        ggplot2::scale_y_continuous(
                breaks = seq_along(labels), labels = abbreviate(labels, getOption("openPrimeR.plot_abbrev"))) + 
        ggplot2::scale_colour_manual(values = col) +
        ggplot2::theme(legend.title = ggplot2::element_text(face = "bold"),
              legend.position = "top")
        # arrow arg doesn't work for linetype ...
        #guides(colour = guide_legend(override.aes = 
                #list(size = 1, linetype = "solid", arrow = arrow(length = unit(1, "cm")))))
       
}

#' Plot the Coverage by Group of Templates
#'
#' Plots one bar for each group of templates: the share that the primers are
#' expected to amplify.
#'
#' @param primers Either a single \code{Primers} object with evaluated primer
#' coverage
#' or a list containing such \code{Primers} objects.
#' @param templates If \code{primers} is a \code{Primers} object,
#' \code{templates} should be a \code{Templates} object.
#' If \code{primers} is a list, then \code{templates} should be a list of
#' \code{Templates} objects, or one \code{Templates} object for all sets. The
#' names of the list label the sets (else their \code{Run}).
#' @param per.mismatch (Deprecated) A logical specifying whether the
#' visualization should be stratified according to the allowed number of
#' mismatches. By default, \code{per.mismatch} is set to \code{FALSE} such that
#' the overall coverage is plotted. Use \code{identity = TRUE} of
#' \code{plot_template_cvg} to mark the coverage without mismatches.
#' @param ... Optional arguments \code{groups} (a character vector of groups to
#' be plotted when \code{primers} is a single primer set),
#' \code{highlight.set} (the identifier of a primer set to be highlighted when
#' \code{primers} is a list),
#' \code{ncol} (a numeric indicating the number of facet columns if
#' \code{primers} is a list),
#' \code{deviation.per.primer} (a boolean indicating whether constraint
#' deviations
#' should be plotted per primer rather than per constraint if \code{primers} is
#' a list)
#' @rdname plot_template_cvg
#' @name plot_template_cvg
#' @aliases plot_template_cvg
#' @return \code{plot_template_cvg} creates a plot showing the number of covered template sequences.
#' @family templates
#' @export
#' @include primers.R templates.R
#' @examples
#' 
#' # Visualize the template coverage of a single primer set
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- check_constraints(primer.df, template.df, settings)
#' p.cvg <- plot_template_cvg(primer.df, template.df)
#' # Compare the coverage of multiple primer sets
#' data(Comparison)
#' primer.data <- Comparison$primers
#' template.data <- Comparison$templates
#' settings <- Comparison$settings
#' template.data <- template.data[1:5]
#' primer.data <- Map(check_constraints, primer.data[1:5], template.data,
#'                    MoreArgs = list(settings = settings))
#' p.cmp.cvg <- plot_template_cvg(primer.data[1:2], template.data[1:2])
setGeneric("plot_template_cvg", 
    function(primers, templates, per.mismatch = FALSE, ...) {
        given <- unpack_design(primers, if (!missing(templates)) templates)
        primers <- given$primers
        templates <- given$templates
        if (isTRUE(per.mismatch)) {
            deprecate_v2("The argument 'per.mismatch' of 'plot_template_cvg'",
                paste("Use 'identity = TRUE' to mark the templates that are",
                    "amplified without mismatches."))
        }
        primers <- without_partners(primers)
        standardGeneric("plot_template_cvg")
})

#' Bar Plot of Template Coverage.
#'
#' Creates a bar plot showing the coverage for every group of template sequences.
#'
#' @param primers A \code{Primers} object with evaluated primer coverage.
#' @param templates A \code{Templates} object containing the template sequences.
#' @param per.mismatch Whether to stratify by mismatches.
#' @param identity Whether to mark the coverage by primers that are identical
#' to the template (no mismatches), next to the expected coverage.
#' @param groups Identifiers of template groups for which plot should be created. By default, \code{groups} is set to \code{NULL} such that all 
#' templates are considered.
#' according to the number of mismatches between primer-template pairs.
#' @return A plot showing the number of covered template sequences.
#' @keywords internal
setMethod("plot_template_cvg", 
    signature(primers = "Primers", templates = "Templates"),
    function(primers, templates, per.mismatch, groups = NULL,
        identity = FALSE) {
        require_packages("ggplot2", "plotting")
    if (length(primers) == 0 || length(templates) == 0) {
        return(NULL)
    } 
    if (!is(primers, "Primers")) {
        stop("Please input a valid primer data frame.")
    }
    if (!is(templates, "Templates")) {
        stop("Please input a valid template data frame.")
    }
    if (covers_nothing(primers)) {
        return(NULL)
    }
    if (per.mismatch) {
        # stratify by mismatches
        p <- plot_template_cvg_mismatches(primers, templates, groups)
    } else {
        p <- plot_template_cvg_unstratified(primers, templates, groups,
            identity)
    }
    return(p)
})

#' Bar Plot of Template Coverage.
#'
#' Creates a bar plot showing the coverage for every group of template sequences.
#'
#' @param primers A \code{Primers} object with evaluated primer coverage.
#' @param templates A \code{Templates} object containing the template sequences.
#' @param groups Identifiers of template groups for which plot should be created. By default, \code{groups} is set to \code{NULL} such that all 
#' templates are considered.
#' according to the number of mismatches between primer-template pairs.
#' @return A plot showing the number of covered template sequences.
#' @keywords internal
plot_template_cvg_unstratified <- function(primers, templates, groups = NULL,
    identity = FALSE) {
    # expected coverage: the calculated one, with the allowed mismatches
    stats <- get_cvg_stats(primers, templates)
    if (length(stats) == 0) {
        warning("No coverage statistics available for the input primers.")
        return(NULL)
    }
    total <- stats[stats$Group == "Total", ]
    plot.df <- stats[stats$Group != "Total", ]
    if (length(groups) != 0 && !"all" %in% groups) {
        plot.df <- plot.df[plot.df$Group %in% groups, ]
    }
    plot.df <- data.frame(Group = as.character(plot.df$Group),
        Covered = plot.df$primer_coverage, Available = plot.df$N,
        stringsAsFactors = FALSE)
    # templates without a group are not part of any group of the statistics
    rest <- c(Available = total$N - sum(plot.df$Available),
        Covered = total$primer_coverage - sum(plot.df$Covered))
    if (rest[["Available"]] > 0 && !length(groups)) {
        plot.df <- rbind(plot.df, data.frame(Group = "(no group)",
            Covered = rest[["Covered"]], Available = rest[["Available"]],
            stringsAsFactors = FALSE))
    }
    plot.df$Ratio <- plot.df$Covered / plot.df$Available
    plot.df$Group <- factor(plot.df$Group,
        levels = plot.df$Group[order(plot.df$Ratio, -plot.df$Available,
            plot.df$Group, decreasing = c(FALSE, TRUE, TRUE),
            method = "radix")])
    title <- paste0("Expected amplification: ", sum(plot.df$Covered), " of ",
        sum(plot.df$Available), " templates (",
        round(100 * sum(plot.df$Covered) / sum(plot.df$Available)), "%)")
    subtitle <- "Amplified by the primer set, per template group"
    plot.df$Label <- paste0(plot.df$Covered, " of ", plot.df$Available,
        "  (", round(100 * plot.df$Ratio), "%)")
    state <- plot_state_colors()
    p <- ggplot2::ggplot(plot.df, ggplot2::aes(y = .data[["Group"]])) +
        ggplot2::geom_col(ggplot2::aes(x = 1), fill = state[["uncovered"]],
            width = 0.55) +
        ggplot2::geom_col(ggplot2::aes(x = .data[["Ratio"]]),
            fill = state[["covered"]], width = 0.55) +
        ggplot2::geom_text(ggplot2::aes(x = 1.03, label = .data[["Label"]]),
            hjust = 0, size = 3.4, colour = "grey25") +
        ggplot2::scale_x_continuous(limits = c(0, 1.38),
            expand = ggplot2::expansion(mult = c(0, 0))) +
        ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
        theme_openprimer() +
        ggplot2::theme(panel.grid = ggplot2::element_blank(),
            axis.text.x = ggplot2::element_blank(),
            axis.text.y = ggplot2::element_text(size = 10, colour = "grey15"))
    if (identity) {
        txt <- get_cvg_stats(primers, templates, allowed.mismatches = 0)
        txt <- txt[match(plot.df$Group, txt$Group), ]
        ident <- data.frame(Group = plot.df$Group,
            Ratio = txt$primer_coverage / plot.df$Available)
        ident <- ident[!is.na(ident$Ratio), ]
        p <- p + ggplot2::geom_segment(data = ident,
            ggplot2::aes(x = .data[["Ratio"]], xend = .data[["Ratio"]],
                y = as.numeric(.data[["Group"]]) - 0.38,
                yend = as.numeric(.data[["Group"]]) + 0.38,
                linetype = "Amplified without mismatches"),
            colour = state[["fail"]], linewidth = 0.9, inherit.aes = FALSE) +
            ggplot2::scale_linetype_manual(name = NULL, values = "solid")
    }
    return(p)
}
#' Preparation of Data for Plotting Mismatch Template Coverage.
#'
#' Creates a data frame for plotting a bar plot for the covered templates per allowed mismatches.
#'
#' @param primer.df A \code{Primers} object.
#' @param template.df A \code{Templates} object.
#' @param allowed.mismatches An optional numeric specifying the number of mismatches to be considered at most for plotting.
#' If not provided, the maximal number of mismatches found for the input primer 
#' set is used.
#' @return A data frame for creating a plot.
#' @keywords internal
prepare_template_cvg_mm_data <- function(primer.df, template.df, allowed.mismatches = NULL) {
    plot.df <- get_template_cvg_data(primer.df, template.df)
    #########################
    # get data for available templates for every mismatch category:
    t.df <- data.frame("Template" = unique(template.df$ID), 
                       "Group" = NA, "Position" = NA, "Number_of_mismatches" = NA)
    m <- match(t.df$Template, template.df$ID)
    t.df$Group <- template.df$Group[m]
    if (length(allowed.mismatches) == 0) {
        allowed.mismatches <- max(plot.df$Number_of_mismatches)
    }
    mm.settings <- seq(0, allowed.mismatches)
    mm.settings <- mm.settings[order(mm.settings)]
    # identify available number of template sequences
    available.data <- vector("list", length(mm.settings))
    for (i in seq_along(mm.settings)) {
        df.a <- t.df
        df.a$Number_of_mismatches <- mm.settings[i]
        available.data[[i]] <- df.a
    }
    available.df <- do.call(rbind, available.data)
    available.df$Status <- as.factor("Available")
    p.df <- rbind(plot.df[, !colnames(plot.df) %in% c("Primer", "Direction")], available.df)
    cvg.groups <- "Coverage"
    all.groups <- c(cvg.groups, "Available Templates")
    levels(p.df$Status) <- all.groups
    # do not consider the exact nbr of mismatches, but the cumulative number (cvg with >= x mismatches rather than cvg with == x mismatches)
    cum.data <- p.df[p.df$Status == "Available Templates", ] # start from available data
    cum.data$Maximal_mismatches <- cum.data$Number_of_mismatches
    for (i in seq_along(mm.settings)) {
        mm <- mm.settings[i]
        for (j in seq_along(cvg.groups)) {
            cvg.status <- cvg.groups[j]
            event.idx <- which(p.df$Status == cvg.status & p.df$Number_of_mismatches <= mm)
            if (length(event.idx) != 0) {
                cur.df <- p.df[event.idx,]
                cur.df$Maximal_mismatches <- mm
                cum.data <- rbind(cum.data, cur.df) 
            }
        }
    }
    o <- order(unique(as.character(cum.data$Group)))
    cum.data$Group <- factor(cum.data$Group, levels = unique(as.character(cum.data$Group))[o])
    # need to plot using identity as stat in order to ensure that bars have all the same width
    plot.df <- ddply(cum.data, c("Group", "Maximal_mismatches", "Status"), summarize, Count = length(substitute(Group)))
    additional.df <- expand.grid(Maximal_mismatches = mm.settings, Group = unique(template.df$Group), Status = unique(plot.df$Status), Count = 0)
    plot.df <- merge(plot.df, additional.df, all = TRUE)
    # for the added, duplicate events, select the 'real events'
    plot.df <- ddply(plot.df, c("Group", "Maximal_mismatches", "Status"), summarize,
                           Count = max(substitute(Count)))
    total.percentages <- TRUE
    if (!total.percentages) {
        idx <- which(plot.df$Status == "Available Templates")
        idx <- idx[!duplicated(plot.df$Group[idx])]
        available.per.group <- plot.df$Count[idx]
        names(available.per.group) <- plot.df$Group[idx]
        m <- match(plot.df$Group, names(available.per.group))
        plot.df$Coverage_Ratio <- plot.df$Count / available.per.group[m]
    } else {
        plot.df$Coverage_Ratio <- plot.df$Count / nrow(template.df)
    }
    return(plot.df)
}
#' Bar Plot of Template Coverage for Mismatches.
#'
#' Creates a bar plot showing the coverage for every group of template sequences.
#'
#' @param primer.df A \code{Primers} object.
#' @param template.df A \code{Templates} object.
#' @param groups Identifiers of template groups for which plot should be created. By default, \code{groups} is set to \code{NULL} such that all 
#' templates are considered.
#' @param nfacets The number of facets columns to plot. By default,
#' \code{nfacets} is set to 2.
#' @return A plot showing the number of covered template sequences.
#' @keywords internal
plot_template_cvg_mismatches <- function(primer.df, template.df, groups = NULL,
                                        nfacets = 2) {
    if (!is.null(groups) && !"all" %in% groups) {
        # select a template subset
        idx <- which(template.df$Group %in% groups)
        template.df <- template.df[idx,]
    }
    plot.df <- prepare_template_cvg_mm_data(primer.df, template.df)
    if (nrow(plot.df) == 0) {
        return(NULL)
    }
    # compute cvg ratio per mismatch setting to show in facet labels:
    cvg.per.mm <- ddply(plot.df, c("Maximal_mismatches", "Status"), here(summarize),
                           Coverage_Ratio = sum(substitute(Count)) / nrow(template.df)) 
    cvg.per.mm <- cvg.per.mm[cvg.per.mm$Status == "Coverage",]
    cvg.info <- paste0("(", round(cvg.per.mm$Coverage_Ratio * 100, 0), "% coverage)")
    plot.df$Maximal_mismatches <- paste0(plot.df$Maximal_mismatches, " ", cvg.info[match(plot.df$Maximal_mismatches, cvg.per.mm$Maximal_mismatches)])
    xlab <- "Group"
    ylab <- "Number of templates"
    title <- "Covered templates: mismatches"
    cols.1 <- brewer_colors(8, "Accent")[c(5, 8)]
    cols.2 <- brewer_colors(8, "Blues")[3]
    colors <- c(cols.1[1], cols.2, cols.1[2])
    names(colors) <- levels(plot.df$Status)
    p <- ggplot2::ggplot(plot.df) + 
        ggplot2::geom_bar(ggplot2::aes(x = .data[["Group"]], y = .data[["Count"]],
                     fill = .data[["Status"]]),
                 position = "dodge", stat = "identity") + 
        ggplot2::xlab(xlab) + ggplot2::ggtitle(title) + 
        ggplot2::ylab(ylab) + 
        ggplot2::theme(axis.text.x = ggplot2::element_text(
                angle = 90, 
                hjust = 1, vjust = 0.5)) +
        ggplot2::scale_fill_manual(values = colors) + 
        ggplot2::facet_wrap(~Maximal_mismatches, ncol = nfacets,
        labeller = ggplot2::label_bquote("Mismatches"<=.(substitute(Maximal_mismatches))))
    return(p)
}
#' Cells of the Comparison of the Template Amplification
#'
#' @param primers,templates Lists of primer sets and template sets.
#' @return A data frame with a row for each set and template group (\code{Run},
#' \code{Group}, \code{Ratio}, \code{Covered}, \code{Available}, \code{Part},
#' \code{Text}, \code{Dark}), with the overall row \code{All templates} in its
#' own part; the sets with the highest overall amplification come first.
#' \code{NULL} without statistics.
#' @keywords internal
template_cvg_cells <- function(primers, templates) {
    run.names <- get_run_names(primers)
    cells <- lapply(seq_along(primers), function(i) {
        stats <- get_cvg_stats(primers[[i]], templates[[i]])
        if (length(stats) == 0) {
            return(NULL)
        }
        data.frame(Run = run.names[i], Group = as.character(stats$Group),
            Covered = stats$primer_coverage, Available = stats$N,
            stringsAsFactors = FALSE)
    })
    cells <- do.call(rbind, cells)
    if (length(cells) == 0 || nrow(cells) == 0) {
        return(NULL)
    }
    cells$Ratio <- cells$Covered / cells$Available
    all.label <- "All templates"
    total <- cells$Group == "Total"
    cells$Group[total] <- all.label
    cells$Part <- ifelse(total, "Overall", "Groups")
    by.set <- cells$Ratio[total][match(unique(cells$Run), cells$Run[total])]
    runs <- unique(cells$Run)[order(-by.set, unique(cells$Run),
        method = "radix")]
    groups <- sort(setdiff(unique(cells$Group), all.label), method = "radix")
    cells$Run <- factor(cells$Run, levels = runs)
    cells$Group <- factor(cells$Group, levels = rev(c(groups, all.label)))
    cells$Part <- factor(cells$Part, levels = c("Groups", "Overall"))
    cells$Text <- paste0(round(100 * cells$Ratio), "%")
    cells$Dark <- factor(cells$Ratio > 0.6, levels = c(FALSE, TRUE))
    cells
}

#' Templates Coverage for Multiple Primer Sets.
#'
#' Plots the coverage of multiple primer sets.
#'
#' @param primers List with primer data frames.
#' @param templates List with template data frames.
#' @param highlight.set Primer sets to be highlighted.
#' @return A plot for comparing primer coverage.
#' @keywords internal
setMethod("plot_template_cvg", 
    signature(primers = "list", templates = "list"),
    function(primers, templates, per.mismatch, highlight.set = NULL) {
        require_packages("ggplot2", "plotting")
    if (length(primers) == 0 || length(templates) == 0) {
        return(NULL)
    }
    if (per.mismatch) {
        p <- plot_template_cvg_comparison_mismatch(primers, templates, highlight.set)
    } else {
        p <- plot_template_cvg_comparison_unstratified(primers, templates, highlight.set)
    }
    return(p)
})
#' Getter for Run Names.
#'
#' Retrieves the run names of the input data.
#'
#' @param primer.data A list with \code{Primers} or \code{Templates}.
#' @return A vector with identifiers for every set.
#' @keywords internal
get_run_names <- function(primer.data) {
    # if primer.data is a named list, use the names of the list
    if (length(primer.data) == 0) {
        return(NULL)
    }
    if (length(names(primer.data) != 0)) {
        run.names <- names(primer.data)
    } else {
        # primer.data is not a named list -> use the 'Run' identifier instead
        #run.names <- unname(unlist(lapply(primer.data, function(x) unique(x$Run))))
        run.names <- lapply(primer.data, function(x) unique(x$Run))
        empty.idx <- which(unlist(lapply(primer.data, function(x) nrow(x) == 0)))
        run.names[empty.idx] <- "Unknown"
        run.names <- unname(unlist(run.names))
    }
    return(run.names)
}
#' Templates Coverage for Multiple Primer Sets.
#'
#' Plots the coverage of multiple primer sets.
#'
#' @param primers List with primer data frames.
#' @param templates List with template data frames.
#' @param highlight.set Primer sets to be highlighted.
#' @return A plot for comparing primer coverage.
#' @keywords internal
plot_template_cvg_comparison_unstratified <- function(primers, templates, highlight.set = NULL) {

    if (length(primers) == 0 || length(templates) == 0) {
        return(NULL)
    }
    cells <- template_cvg_cells(primers, templates)
    if (is.null(cells)) {
        return(NULL)
    }
    runs <- levels(cells$Run)
    if (length(highlight.set) != 0) {
        # check whether highlight set is specified correctly
        m <- match(highlight.set, runs)
        na.idx <- which(is.na(m))
        if (length(na.idx) != 0) {
            msg <- paste("Highlight set not available in data:",
                paste(highlight.set[na.idx], collapse = ","))
            warning(msg)
            highlight.set <- highlight.set[!is.na(m)]
        }
    }
    p <- ggplot2::ggplot(cells, ggplot2::aes(x = .data[["Run"]],
            y = .data[["Group"]])) +
        ggplot2::geom_tile(ggplot2::aes(fill = .data[["Ratio"]]),
            colour = "white", linewidth = 0.8) +
        ggplot2::scale_fill_gradient(low = "#DCEBF7", high = "#08306B",
            limits = c(0, 1), labels = percent_labels, na.value = "grey95",
            name = "Templates\namplified",
            guide = ggplot2::guide_colourbar(barheight = 6, barwidth = 0.7)) +
        ggplot2::scale_x_discrete(position = "top") +
        ggplot2::facet_grid(Part ~ ., scales = "free_y", space = "free_y") +
        ggplot2::labs(title = "Amplification of the templates by set",
            subtitle = "Share of the templates of each group that a set amplifies",
            x = NULL, y = NULL) +
        ggplot2::coord_cartesian(clip = "off") +
        theme_openprimer() +
        ggplot2::theme(panel.grid = ggplot2::element_blank(),
            strip.text = ggplot2::element_blank(),
            panel.spacing.y = grid::unit(10, "pt"),
            axis.text.x = ggplot2::element_text(size = 10, angle = 45,
                hjust = 0, vjust = 0),
            plot.margin = grid::unit(c(5, 60, 5, 5), "pt"),
            legend.position = "right")
    if (length(runs) <= 14) {
        p <- p + ggplot2::geom_text(ggplot2::aes(label = .data[["Text"]],
                colour = .data[["Dark"]]), size = 3.2, show.legend = FALSE) +
            ggplot2::scale_colour_manual(values = c("grey10", "white"))
    }
    if (length(highlight.set) != 0) {
        marked <- cells[cells$Run %in% highlight.set, ]
        p <- p + ggplot2::geom_tile(data = marked, fill = NA, colour = "black",
            linewidth = 1)
    }
    return(p)
}
#' Templates Coverage for Multiple Primer Sets.
#'
#' Plots the coverage of multiple primer sets.
#'
#' @param primers List with primer data frames.
#' @param templates List with template data frames.
#' @param highlight.set Primer sets to be highlighted.
#' @return A plot for comparing primer coverage.
#' @keywords internal
plot_template_cvg_comparison_mismatch <- function(primers, templates, 
            highlight.set = NULL) {

    if (length(primers) == 0 || length(templates) == 0) {
        return(NULL)
    }
    run.names <- get_run_names(primers)
    max.mm <- max(vapply(primers, max_site_mismatches, numeric(1)))
    cvg <- lapply(seq_along(primers), function(x) {
        # supply allowed mismatch arg to show the same number of mismatches for all sets in the plot's facets
        plot.df <- prepare_template_cvg_mm_data(primers[[x]], templates[[x]],
                    allowed.mismatches = max.mm)
        if (length(plot.df) != 0) {
            # only select the expected coverage events
            plot.df <- plot.df[plot.df$Status == "Coverage",]
            # annotate with Run
            plot.df <- cbind("Run" = run.names[x], plot.df)
        }
    })
    plot.df <- do.call(rbind.fill, cvg)
    if (length(plot.df) == 0 || nrow(plot.df) == 0) {
        return(NULL)
    }
    title <- "Coverage of the template sequences"
    # the full names identify the sets, the abbreviated ones are the labels
    run.levels <- sort(unique(as.character(plot.df$Run)))
    labels <- make.unique(as.character(abbreviate(run.levels,
        getOption("openPrimeR.plot_abbrev"))))
    full.runs <- plot.df$Run
    plot.df$Run <- factor(as.character(full.runs), levels = run.levels,
        labels = labels)
    if (length(highlight.set) != 0) {
        # check whether highlight set is specified correctly
        m <- match(highlight.set, full.runs)
        na.idx <- which(is.na(m))
        if (length(na.idx) != 0) {
            msg <- paste("Highlight set not available in data:",
                paste(highlight.set[na.idx], collapse = ","))
            warning(msg)
            highlight.set <- highlight.set[!is.na(m)]
        }
    }
    pal <- getOption("openPrimeR.plot_colors")["Group"] # the RColorBrewer palette to use
    colors <- colorRampPalette(brewer_colors(8, pal))(length(unique(plot.df$Group)))
    p <- ggplot2::ggplot(plot.df, ggplot2::aes(x = .data[["Run"]], y = .data[["Coverage_Ratio"]], fill = .data[["Group"]], group = .data[["Group"]])) + 
        ggplot2::geom_bar(stat = "identity") + 
        ggplot2::facet_wrap(~Maximal_mismatches,
            labeller = ggplot2::label_bquote("Mismatches"<=.(substitute(Maximal_mismatches)))
        ) + 
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1)) +
        ggplot2::scale_y_continuous(labels = percent_labels, limits = c(0, 1)) +
        ggplot2::ggtitle(title) +
        ggplot2::ylab("Coverage") +
        ggplot2::scale_fill_manual(values = colors)
    if (length(highlight.set) != 0) {
        # highlight selected sets
        sel <- run.levels %in% highlight.set
        p <- p + ggplot2::theme(
                axis.text.x = ggplot2::element_text(
                    face=ifelse(sel, "bold","plain"),
                    colour = ifelse(sel, "grey20", "grey30")))
    }
    return(p)
}

#' Number of Distinct Primers that Cover Templates
#'
#' @param covered The comma-separated IDs of the primers that cover each of
#' several templates.
#' @return The number of distinct primers over all of the templates.
#' @keywords internal
n_distinct_covering <- function(covered) {
    ids <- unlist(strsplit(as.character(covered), split = ","))
    length(unique(ids[!is.na(ids) & ids != ""]))
}
# the table of coverage statistics, as the numbers or for viewing
format_cvg_stats <- function(df, for.viewing) {
    out.df <- df
    if (for.viewing) {
        cols.both <- c("Group", "Coverage", "Coverage_fw", "Coverage_rev")
        out.names <- c("Group", "Coverage", "Coverage (fw)", "Coverage (rev)")
        mode <- "both"
        if (sum(out.df$N_primer_rev) == 0 || sum(out.df$N_primer_fw) == 0) {
            mode <- "single"
        }
        if (mode == "single") {
            out.df <- out.df[, cols.both[seq_len(2)]]
            colnames(out.df) <- out.names[seq_len(2)]
        } else {
            out.df <- out.df[, cols.both]
            colnames(out.df) <- out.names
        }
    }
    out.df
}

#' @rdname AnalysisStats
#' @name AnalysisStats
#' @aliases get_cvg_stats
#' @return \code{get_cvg_stats} returns a data frame whose entries provide 
#' the coverage of templates per group of templates.
#' @export
#' @include primers.R templates.R
#' @examples
#' 
#' # Coverage statistics for a single primer set
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- check_constraints(primer.df, template.df, settings)
#' cvg.stats <- get_cvg_stats(primer.df, template.df)
#' # Coverage statistics for multiple primer sets
#' data(Comparison)
#' primer.data <- Comparison$primers
#' template.data <- Comparison$templates
#' settings <- Comparison$settings
#' template.data <- template.data[1:5]
#' primer.data <- Map(check_constraints, primer.data[1:5], template.data,
#'                    MoreArgs = list(settings = settings))
#' cvg.stats.comp <- get_cvg_stats(primer.data[1:2], template.data[1:2])
setGeneric("get_cvg_stats", 
    function(primers, templates, for.viewing = FALSE, total.percentages = FALSE, 
            allowed.mismatches = Inf, cvg.definition = c("constrained", "basic")) {
        primers <- without_partners(primers)
        standardGeneric("get_cvg_stats")
})
#' Coverage Statistics of a Primer Set.
#'
#' Retrieve statistics on the templates that are covered by a primer set.
#'
#' @param for.viewing Whether the table should be formatted
#' for viewing rather than processing.
#' @param total.percentages Whether group coverage percentages
#' should relate to all template sequences or just those templates
#' belonging to a specific group.
#' @param allowed.mismatches The maximal allowed number of mismatches.
#' By default, the number of mismatches is not restricted. 
#' @param cvg.definition If \code{cvg.definition} is set to
#' "constrained", the statistics for the expected
#' coverage (after applying the coverage constraints) are retrieved.
#' The value "basic" (string matching without the coverage constraints) is
#' deprecated and gives the same as "constrained".
#' @return Data frame with coverage statistics.
#' @keywords internal
setMethod("get_cvg_stats", signature(primers = "Primers"), 
    function(primers, templates, for.viewing = FALSE, total.percentages = FALSE, 
             allowed.mismatches = Inf, cvg.definition = c("constrained", "basic")) {

    # compute some stats on the coverage table structure: group | nbr templates |
    # [nbr covered | covered percent |]
    if (!is(primers, "Primers")) {
        stop("Please input a valid primer data frame.")
    }
    if (!is(templates, "Templates")) {
        stop("Please input a valid template data frame.")
    }
    # an evaluation of these primers on these templates is the source; with
    # the sites that the evaluation holds, "basic" and "constrained" coincide
    cvg.definition <- coverage_definition(cvg.definition)
    ev <- evaluation_if_possible(primers)
    if (!is.null(ev) && identical(ev$templates$template, templates$ID)) {
        if (is.finite(allowed.mismatches)) {
            ev <- evaluation_at(primers, allowed.mismatches)
        }
        return(format_cvg_stats(
            cvg_stats_from_tables(ev, total.percentages), for.viewing))
    }
    if (!"Covered_Seqs" %in% colnames(primers) || !"primer_coverage" %in% colnames(primers)) {
        warning("get_cvg_stats: Primer/template coverage not available.")
        return(NULL)  # not possible
    }
    cvg.definition <- coverage_definition(cvg.definition)
    # update primer & template coverage according to the input conditions:
    primers <- update_primer_cvg(primers, templates, allowed.mismatches = allowed.mismatches, cvg.definition = cvg.definition)
    templates <- update_template_cvg(templates, primers)
    if (total.percentages) {
        # normalize coverage by total number of templates
        df <- ddply(templates, "Group", here(summarize), N = nrow(templates),
            N_primer = n_distinct_covering(substitute(Covered_By_Primers)), 
            primer_coverage = length(which(substitute(primer_coverage) > 0)), 
            Coverage_Ratio = sum(substitute(primer_coverage))/nrow(templates),
            N_primer_fw = n_distinct_covering(substitute(Covered_By_Primers_fw)), 
            primer_coverage_fw = length(which(substitute(primer_coverage_fw) > 0)), 
            Coverage_Ratio_fw = sum(substitute(primer_coverage_fw))/nrow(templates),
            N_primer_rev = n_distinct_covering(substitute(Covered_By_Primers_rev)), 
            primer_coverage_rev = length(which(substitute(primer_coverage_rev) > 0)), 
            Coverage_Ratio_rev = sum(substitute(primer_coverage_rev))/nrow(templates))
    } else {
        # normalize coverage by number of templates per group
        df <- ddply(templates, "Group", here(summarize), N = length(substitute(Group)), N_primer = n_distinct_covering(substitute(Covered_By_Primers)), primer_coverage = length(which(substitute(primer_coverage) > 0)), 
            Coverage_Ratio = sum(substitute(primer_coverage))/length(substitute(Group)), N_primer_fw = n_distinct_covering(substitute(Covered_By_Primers_fw)), primer_coverage_fw = length(which(substitute(primer_coverage_fw) > 
                0)), Coverage_Ratio_fw = sum(substitute(primer_coverage_fw))/length(substitute(Group)), 
            N_primer_rev = n_distinct_covering(substitute(Covered_By_Primers_rev)), primer_coverage_rev = length(which(substitute(primer_coverage_rev) > 
                0)), Coverage_Ratio_rev = sum(substitute(primer_coverage_rev))/length(substitute(Group)))
    }
    # order by groups
    o <- order(df$Group)
    df <- df[o, ]
    # summary of all groups in 'Total' row
    df <- rbind(data.frame(Group = "Total", N = nrow(templates), N_primer = nrow(primers), 
        primer_coverage = sum(df$primer_coverage), Coverage_Ratio = sum(df$primer_coverage)/nrow(templates), 
        N_primer_fw = length(which(primers$Forward != "")), primer_coverage_fw = sum(df$primer_coverage_fw), 
        Coverage_Ratio_fw = sum(df$primer_coverage_fw)/nrow(templates), N_primer_rev = length(which(primers$Reverse != 
            "")), primer_coverage_rev = sum(df$primer_coverage_rev), Coverage_Ratio_rev = sum(df$primer_coverage_rev)/nrow(templates), 
        stringsAsFactors = FALSE), data.frame(df, stringsAsFactors = FALSE))
    df$Coverage <- paste(df$primer_coverage, " of ", df$N, " (", round(df$Coverage_Ratio * 
        100, 2), "%)", sep = "")
    df$Coverage_fw <- paste(df$primer_coverage_fw, " of ", df$N, " (", round(df$Coverage_Ratio_fw * 
        100, 2), "%)", sep = "")
    df$Coverage_rev <- paste(df$primer_coverage_rev, " of ", df$N, " (", round(df$Coverage_Ratio_rev * 
        100, 2), "%)", sep = "")
    out.df <- format_cvg_stats(df, for.viewing)
    return(out.df)
})
#' Coverage Statistics for Multiple Primer Sets.
#'
#' Retrieve statistics on covered templates for multiple primer sets.
#'
#' @param primers A list with objects of class \code{Primers} containing
#' primers with evaluated coverage.
#' @param templates A list with objects of class \code{Templates} containing
#' templates with evaluated coverage.
#' @param for.viewing Whether the table should be formatted
#' for viewing rather than processing.
#' @param total.percentages Whether group coverage percentages
#' should relate to all template sequences or just those templates
#' belonging to a specific group.
#' @param allowed.mismatches The maximal allowed number of mismatches.
#' By default, the number of mismatches is not restricted. 
#' @param cvg.definition If \code{cvg.definition} is set to
#' "constrained", the statistics for the expected
#' coverage (after applying the coverage constraints) are retrieved.
#' The value "basic" (string matching without the coverage constraints) is
#' deprecated and gives the same as "constrained".
#' @return Data frame with coverage statistics.
#' @keywords internal
setMethod("get_cvg_stats", signature(primers = "list"),
    function(primers, templates, for.viewing = FALSE, total.percentages = FALSE,
             allowed.mismatches = Inf, cvg.definition = c("constrained", "basic")) {


    if (length(primers) == 0 || length(templates) == 0) {
        return(NULL)
    }
    template.classes <- vapply(templates, function(x) class(x)[1], character(1))
    primer.classes <- vapply(primers, function(x) class(x)[1], character(1))
    if (any(template.classes != "Templates") || any(primer.classes != "Primers")) {
        stop("Check types of primers/templates.")
    }
    runs <- get_run_names(primers)
    stats <- lapply(seq_along(primers), function(x)  {
                df <- get_cvg_stats(primers[[x]], templates[[x]], FALSE,
                    total.percentages, allowed.mismatches = allowed.mismatches,
                    cvg.definition = cvg.definition)
                if (length(df) == 0) {
                    return(NULL)
                }
                groups <- as.character(df$Group)
                if (for.viewing) {
                    # only select the coverage entry
                    cvg <- df[, which(colnames(df) == "Coverage_Ratio") ]
                    # format cvg
                    cvg <- paste0(round(cvg * 100, 1), "%")
                    df <- data.frame(Run = runs[x], Coverage = t(cvg), stringsAsFactors = FALSE)
                } else {
                    df <- data.frame(cbind(Run = runs[x], t(df)), stringsAsFactors = FALSE)
                }
                colnames(df) <- c("Run", groups)
                return(df)
            })
    stat.df <- do.call(rbind.fill, stats)
    if (ncol(stat.df) >= 3) {
        # don't change Run & Total columns
        idx <- seq(3, ncol(stat.df))
        group.order <- colnames(stat.df)[idx]
        # order the group columns by name (the columns move with their names)
        stat.df <- stat.df[, c(1, 2, 2 + order(group.order)), drop = FALSE]
    }
    # order rows by 'Run':
    stat.df <- stat.df[order(stat.df$Run), ]
    return(stat.df)
})
