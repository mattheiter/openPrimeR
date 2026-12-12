# The deprecated plot_primer_cvg() (split from plots_coverage.R, E9-34).

#' @rdname Plots
#' @name Plots
#' @aliases plot_primer_cvg
#' @return \code{plot_primer_cvg} creates a plot showing the coverage of individual primers.
#' @export
#' @include primers.R templates.R
setGeneric(
    "plot_primer_cvg",
    function(primers, templates, per.mismatch = FALSE, ...) {
        deprecate_v2("'plot_primer_cvg'", "openPrimeR 2 merges this plot into other views.")
        standardGeneric("plot_primer_cvg")
    }
)
#' Plot Individual Primer Coverage.
#'
#' Shows which templates are covered by individual primers.
#'
#' @param per.mismatch Whether the coverage should
#' be broken down for individual settings of allowed mismatches.
#' @return A bar plot showing the coverage of individual primers.
#' @keywords internal
setMethod(
    "plot_primer_cvg",
    signature(primers = "Primers", templates = "Templates"),
    function(primers, templates, per.mismatch = FALSE, groups = NULL) {
        require_packages("ggplot2", "plotting")

        if (length(primers) == 0 || nrow(primers) == 0 || length(templates) == 0) {
            return(NULL)
        }
        if (!is(primers, "Primers")) {
            stop("Please input a valid primer data frame.")
        }
        if (!is(templates, "Templates")) {
            stop("Please input a valid template data frame.")
        }
        if (per.mismatch) {
            p <- plot_primer_cvg_mismatches(primers, templates)
        } else {
            p <- plot_primer_cvg_unstratified(primers, templates, groups = groups)
        }
        return(p)
    }
)
#' Plot Multiple Primer Coverages.
#'
#' Plots the coverage of individual primers for multiple sets.
#'
#' @param primers List with \code{Primers} objects.
#' @param templates List with \code{Templates} objects.
#' @param per.mismatch Whether the coverage should
#' be broken down for individual settings of allowed mismatches.
#' @return A bar plot showing the coverage of individual primers.
#' @keywords internal
setMethod(
    "plot_primer_cvg",
    signature(primers = "list", templates = "list"),
    function(primers, templates, per.mismatch = FALSE) {
        require_packages("ggplot2", "plotting")

        if (length(primers) == 0 || length(templates) == 0) {
            return(NULL)
        }
        if (per.mismatch) {
            warning("Not supported yet.")
            return(NULL)
        } else {
            # alias for existing exported function
            p <- plot_constraint(primers, NULL, "primer_coverage")
        }
        return(p)
    }
)
#' Plot Individual Primer Coverage.
#'
#' Plots the coverage of individual primers.
#'
#' @param p.df Primer data frame.
#' @param template.df Template data frame.
#' @param groups Optional identifiers of template groups to be considered.
#' If not provided, all template groups are considered.
#' @return A bar plot showing the coverage of individual primers.
#' @keywords internal
plot_primer_cvg_unstratified <- function(p.df, template.df, groups = NULL) {
    # Select only the selected groups of templates:
    if (!is.null(groups) && !"all" %in% groups) { # select subset
        template.df <- template.df[which(template.df$Group %in% groups), ]
    }
    title <- "Template coverage per primer"
    xlab <- "Primer Identifier"
    title <- "Template coverage per primer and group"
    # annotate p.df with strat column
    m <- covered_indices(p.df, template.df)
    plot.df <- NULL
    strat <- "Group"
    for (i in seq_along(m)) {
        missing.groups <- unique(template.df$Group)
        new.data <- NULL
        if (length(m[[i]]) != 0) {
            hit.groups <- unique(template.df[m[[i]], strat])
            new.data <- data.frame(ID = rep(p.df[i, "ID"], length(hit.groups)))
            new.data[, strat] <- hit.groups
            cvd.idx <- m[[i]]
            cvg.idx <- lapply(seq_along(hit.groups), function(x) {
                s <- hit.groups[x]
                sel <- which(template.df[cvd.idx, strat] == s)
                cvd.idx[sel]
            })
            cvg.counts <- vapply(cvg.idx, length, integer(1))
            cvd.seqs <- sapply(cvg.idx, function(x) {
                paste(template.df$Identifier[x],
                    collapse = ","
                )
            })
            available.seqs.per.group <- sapply(hit.groups, function(x) length(which(template.df$Group == x)))
            new.data$primer_coverage <- cvg.counts / available.seqs.per.group # percentage of group templates covered
            new.data$Covered_Seqs <- cvd.seqs
            missing.groups <- setdiff(unique(template.df$Group), new.data$Group)
        }
        # also add all combinations for missing groups -> ensures bar width stays constant throughout the plot observations
        missing.df <- data.frame(
            ID = rep(p.df$ID[i], length(missing.groups)), Group = missing.groups,
            primer_coverage = rep(0, length(missing.groups)), Covered_Seqs = rep("", length(missing.groups))
        )
        new.data <- rbind(new.data, missing.df)
        plot.df <- rbind(plot.df, new.data)
    }
    ###
    ylab <- "Covered Templates"
    pal <- getOption("openPrimeR.plot_colors")[strat] # the RColorBrewer palette to use
    group.colors <- colorRampPalette(brewer_colors(8, pal))(length(unique(plot.df[, strat])))
    plot.df$ID <- factor(plot.df$ID)
    unique.cvd.idx <- compute_unique_covered_idx(plot.df, template.df)
    unique.cvg <- vapply(unique.cvd.idx, length, integer(1))
    unique.cvg.ratio <- unique.cvg / nrow(template.df)
    p.df.unique <- plot.df
    p.df.unique$Coverage_Type <- "Unique Coverage"
    plot.df$Coverage_Type <- "Overall Coverage"
    p.df.unique$primer_coverage <- unique.cvg.ratio
    plot.df <- rbind(plot.df, p.df.unique)
    levels(plot.df$ID) <- abbreviate(levels(plot.df$ID), getOption("openPrimeR.plot_abbrev"))
    plot.df <- plot.df[plot.df$Coverage_Type == "Overall Coverage", ] # only plot overall cvg
    bar.width <- 0.75
    dist.buffer <- (1 - 0.75) / 2
    # add shading for every primer region in the plot to differentiate them better
    base.pos <- seq_along(unique(plot.df$ID))
    starts <- base.pos - 0.5 + dist.buffer
    ends <- base.pos + 0.5 - dist.buffer
    rects <- data.frame(
        xstart = starts, xend = ends,
        ymin = 0, ymax = 1
    )
    rects$col <- factor(rep(c(0, 1), nrow(rects))[seq_len(nrow(rects))])
    # only retain rectangles alternately
    rects <- rects[rects$col == 0, ]
    p <- ggplot2::ggplot() +
        ggplot2::geom_bar(
            data = plot.df, stat = "identity", position = "dodge",
            ggplot2::aes(
                x = .data[["ID"]], y = .data[["primer_coverage"]],
                fill = .data[[strat]]
            ), width = bar.width, show.legend = TRUE
        ) +
        ggplot2::geom_rect(
            data = rects, ggplot2::aes(xmin = .data[["xstart"]], xmax = .data[["xend"]], ymin = .data[["ymin"]], ymax = .data[["ymax"]]),
            fill = "grey60", alpha = 0.15, inherit.aes = FALSE, show.legend = FALSE
        ) +
        ggplot2::xlab(xlab) +
        ggplot2::ggtitle(title) +
        ggplot2::ylab(ylab) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(
            angle = 60,
            hjust = 1
        )) +
        ggplot2::scale_fill_manual(values = group.colors) +
        ggplot2::scale_y_continuous(limits = c(0, 1), labels = percent_labels)
    return(p)
}

#' Data for Mismatch Primer Coverage Plot.
#'
#' Ensures that there's an entry for every possible mismatch setting.
#'
#' @param primer.df A \code{Primers} object.
#' @param template.df A \code{Templates} object.
#' @return A data frame for plotting mismatch primer coverage.
#' @keywords internal
get_primer_cvg_mm_plot_df <- function(primer.df, template.df) {
    full.df <- prepare_mm_plot(primer.df, template.df)
    full.df <- full.df[full.df$Coverage_Type == "constrained", ]
    # go from individual mismatches to individual coverage events
    df <- ddply(full.df, c("Primer", "Template", "Group"), summarize,
        Position = unique(substitute(Position_3terminus)),
        Number_of_mismatches = unique(substitute(Number_of_mismatches))
    )
    # for every primer and group, ensure that there's an entry for every number of mismatches:
    count.df <- ddply(df, c("Primer", "Group", "Number_of_mismatches"), summarize,
        Coverage = length(unique(substitute(Template)))
    )
    if (nrow(df) == 0) {
        # just plot a single facet to show nothing is covered
        max.mm <- 0
    } else {
        max.mm <- max(df$Number_of_mismatches)
    }
    result.data <- vector("list", max.mm + 1)
    for (i in seq(0, max.mm)) {
        additional.df <- data.frame(
            Primer = unlist(lapply(seq_len(nrow(primer.df)), function(x) rep(primer.df$ID[x], length(unique(template.df$Group))))),
            Group = unlist(lapply(seq_len(nrow(primer.df)), function(x) unique(template.df$Group))),
            Number_of_mismatches = i, Coverage = 0
        )
        count.df <- merge(count.df, additional.df, all = TRUE)
    }
    # ensure that for duplicate entries (0 coverage entries), the one with the maximal coverage is chosen:
    count.df <- ddply(count.df, c("Primer", "Group", "Number_of_mismatches"), summarize,
        Coverage = max(substitute(Coverage))
    )
    # make the counts cumulative
    count.df$Cumulative_Coverage <- ave(count.df$Coverage, count.df$Primer, count.df$Group, FUN = cumsum)
    # determine ratio of covered seqs per group
    group.counts <- table(template.df$Group) # match to count.df$Group for division
    m <- match(count.df$Group, names(group.counts))
    count.df$Coverage_Ratio <- count.df$Cumulative_Coverage / as.vector(group.counts[m])
    o <- order(unique(as.character(count.df$Group)))
    count.df$Group <- factor(count.df$Group, levels = unique(as.character(count.df$Group))[o])
    colnames(count.df)[colnames(count.df) == "Number_of_mismatches"] <- "Maximal_mismatches"
    count.df$Primer <- factor(abbreviate(count.df$Primer, getOption("openPrimeR.plot_abbrev")), levels = abbreviate(levels(count.df$Primer), getOption("openPrimeR.plot_abbrev"))) # shorter identifiers
    return(count.df)
}
#' Plot of Individual Primer Coverage and Mismatches.
#'
#' Plots the coverage of individual primers for different mismatch settings.
#'
#' @param primer.df A \code{Primers} object.
#' @param template.df A \code{Templates} object.
#' @param groups Optional identifiers of template groups to be considered.
#' If not provided, all template groups are considered.
#' @param nfacets A numeric providing the number of facet columns to use.
#' By default, \code{nfacets} is set to \code{NULL} such that a
#' suitable number of columns is chosen automatically.
#' @return A bar plot showing the coverage of individual primers for different mismatch settings.
#' @keywords internal
plot_primer_cvg_mismatches <- function(primer.df, template.df, groups = NULL,
                                       nfacets = NULL) {
    # select template group subset
    if (!is.null(groups) && !"all" %in% groups) { # select subset
        idx <- which(template.df$Group %in% groups)
        template.df <- template.df[idx, ]
    }
    # retrieve cvg stats of each primer:
    count.df <- get_primer_cvg_mm_plot_df(primer.df, template.df)
    pal <- getOption("openPrimeR.plot_colors")["Group"] # the RColorBrewer palette to use
    group.colors <- colorRampPalette(brewer_colors(8, pal))(length(unique(count.df[, "Group"])))
    p <- ggplot2::ggplot(count.df) +
        ggplot2::geom_bar(
            width = 0.75, position = "stack", stat = "identity",
            ggplot2::aes(.data[["Primer"]],
                .data[["Cumulative_Coverage"]],
                fill = .data[["Group"]]
            )
        ) +
        ggplot2::xlab("Primer") +
        ggplot2::ggtitle("Mismatch primer coverage") +
        ggplot2::ylab("Number of covered templates") +
        ggplot2::theme(axis.text.x = ggplot2::element_text(
            angle = 90, # angle @ 90 to prevent overplotting when facetting
            hjust = 1
        )) +
        ggplot2::scale_fill_manual(values = group.colors) +
        ggplot2::facet_wrap(~Maximal_mismatches,
            ncol = nfacets,
            labeller = ggplot2::label_bquote("Mismatches" <= .(substitute(Maximal_mismatches)))
        )
    return(p)
}
