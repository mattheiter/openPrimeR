# Shared pieces of the plots (ticket E10-18): one theme, one palette and one
# way to shorten identifiers.

#' Shorten Identifiers for Plot Labels
#'
#' Shortens identifiers to at most \code{max.length} characters. A prefix or
#' suffix that all identifiers share is removed first, because it tells
#' nothing in a plot. Longer identifiers are cut in the middle, so that both
#' the start and the end stay visible. The result is unique: identifiers that
#' differ never end up with the same label.
#'
#' @param x A character vector of identifiers.
#' @param max.length The longest label.
#' @return A character vector of the length of \code{x}.
#' @keywords internal
short_ids <- function(x, max.length = NULL) {
    if (is.null(max.length)) {
        max.length <- getOption("openPrimeR.plot_abbrev", 15)
    }
    x <- as.character(x)
    keys <- unique(x[!is.na(x)])
    labels <- keys
    if (length(keys) > 1) {
        labels <- strip_shared_ends(labels)
    }
    labels <- vapply(labels, cut_middle, character(1), max.length = max.length,
        USE.NAMES = FALSE)
    # distinct identifiers keep distinct labels
    dup <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
    if (any(dup)) {
        stem <- substr(labels[dup], 1, max(1, max.length - 3))
        labels[dup] <- paste0(stem, "~", seq_along(stem))
    }
    labels[match(x, keys)]
}

# remove the prefix and the suffix that all strings share, up to the last
# separator so that no word is cut
strip_shared_ends <- function(x) {
    split <- strsplit(x, "")
    n <- min(lengths(split))
    same <- function(chars) {
        length(unique(chars)) == 1
    }
    pre <- 0
    while (pre < n - 1 && same(vapply(split, `[`, "", pre + 1))) {
        pre <- pre + 1
    }
    prefix <- substr(x[1], 1, pre)
    cut <- regexpr("[^|_ :.*-]*$", prefix)
    pre <- if (cut > 0) cut - 1 else pre
    suf <- 0
    last <- function(s) s[length(s) - suf]
    while (suf < n - pre - 1 && same(vapply(split, last, ""))) {
        suf <- suf + 1
    }
    suffix <- substring(x[1], nchar(x[1]) - suf + 1)
    keep <- regexpr("^[^|_ :.*-]*", suffix)
    suf <- suf - attr(keep, "match.length")
    out <- substr(x, pre + 1, nchar(x) - suf)
    out[nchar(out) == 0] <- x[nchar(out) == 0]
    out
}

cut_middle <- function(x, max.length) {
    if (is.na(x) || nchar(x) <= max.length) {
        return(x)
    }
    keep <- max(max.length - 1, 2)
    head <- ceiling(keep * 2 / 3)
    paste0(substr(x, 1, head), "\u2026",
        substring(x, nchar(x) - (keep - head) + 1))
}

#' Colours of the Plots
#'
#' A palette that stays distinguishable for people with colour vision
#' deficiency (Okabe and Ito).
#'
#' @param n The number of colours. Beyond eight, the colours are recycled with
#' a warning-free fallback to interpolation.
#' @return A vector of colours.
#' @keywords internal
plot_palette <- function(n = 8) {
    base <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9",
        "#D55E00", "#F0E442", "#000000")
    if (n <= length(base)) {
        return(base[seq_len(n)])
    }
    grDevices::colorRampPalette(base)(n)
}

# the two states used by many plots
plot_state_colors <- function() {
    c(covered = "#0072B2", uncovered = "#D9D9D9", fail = "#D55E00",
        pass = "#009E73")
}

#' Theme of the openPrimeR Plots
#'
#' A light theme with horizontal labels and no panel background, used by all
#' plots of the package.
#'
#' @param base.size The base font size.
#' @return A \code{ggplot2} theme.
#' @keywords internal
theme_openprimer <- function(base.size = 11) {
    ggplot2::theme_minimal(base_size = base.size) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold"),
            axis.text = ggplot2::element_text(colour = "grey10"),
            axis.title = ggplot2::element_text(colour = "grey10"),
            strip.text = ggplot2::element_text(face = "bold", hjust = 0,
                colour = "grey10"),
            legend.text = ggplot2::element_text(colour = "grey10"),
            plot.subtitle = ggplot2::element_text(colour = "grey25"),
            plot.title.position = "plot",
            plot.caption = ggplot2::element_text(colour = "grey40"),
            panel.grid.minor = ggplot2::element_blank(),
            legend.title = ggplot2::element_text(face = "bold"),
            legend.position = "bottom")
}

#' Readable Names of the Constraints
#'
#' Names for the labels of plots. Constraints that are not known keep their
#' short name.
#'
#' @param ids Constraint identifiers, e.g. \code{gc_ratio}.
#' @param fallback Names for the unknown identifiers, one per identifier.
#' @return A character vector of the length of \code{ids}.
#' @keywords internal
constraint_labels <- function(ids, fallback = ids) {
    known <- c(
        primer_length = "Primer length",
        gc_clamp = "GC clamp",
        gc_ratio = "GC content",
        no_runs = "Base runs",
        no_repeats = "Base repeats",
        melting_temp_range = "Melting temperature",
        self_dimerization = "Self dimers",
        secondary_structure = "Hairpins",
        primer_coverage = "Amplifies templates",
        melting_temp_diff = "Tm spread",
        cross_dimerization = "Cross dimers")
    out <- unname(known[as.character(ids)])
    out[is.na(out)] <- fallback[is.na(out)]
    out
}

#' Axis Labels of the Constraints
#'
#' Names of the properties with their units, for the panels of the plots of
#' values. Unknown constraints get their identifier with spaces.
#'
#' @param ids Constraint identifiers.
#' @return A character vector of the length of \code{ids}.
#' @keywords internal
constraint_axis_labels <- function(ids) {
    known <- c(
        primer_length = "Primer length (bases)",
        gc_clamp = "G or C among the last 5 bases",
        gc_ratio = "GC content (fraction of bases)",
        no_runs = "Longest run of one base",
        no_repeats = "Longest repeat of a base pair",
        melting_temp_range = "Melting temperature (\u00b0C)",
        melting_temp_diff = "Melting temperature spread (\u00b0C)",
        self_dimerization = "Self dimer \u0394G at 37 \u00b0C (kcal/mol)",
        secondary_structure = "Hairpin \u0394G at 37 \u00b0C (kcal/mol)",
        cross_dimerization = "Cross dimer \u0394G at 37 \u00b0C (kcal/mol)",
        primer_coverage = "Templates covered by the primer")
    out <- unname(known[as.character(ids)])
    out[is.na(out)] <- gsub("_", " ", as.character(ids)[is.na(out)])
    out
}

#' Values of Primers in Long Form
#'
#' One row for each primer and property, with the values that belong to the
#' direction of the primer (forward values for forward primers, reverse values
#' for reverse ones, the single value of a property of both).
#'
#' @param df A data frame (or \code{Primers} object) with \code{ID},
#' \code{Run}, \code{Forward}, \code{Reverse} and the value columns.
#' @param con.cols A named list: the names are the constraints and the
#' entries the columns with their values.
#' @return A data frame with \code{ID}, \code{Run}, \code{Constraint} (the
#' name), \code{Value} and \code{Direction}.
#' @keywords internal
constraint_long <- function(df, con.cols) {
    df <- asS3(df)
    cols <- unlist(con.cols)
    owner <- rep(names(con.cols), lengths(con.cols))
    long <- lapply(seq_along(cols), function(i) {
        direction <- if (grepl("_fw$", cols[i])) {
            "Forward"
        } else if (grepl("_rev$", cols[i])) {
            "Reverse"
        } else {
            "Overall"
        }
        keep <- switch(direction, Forward = df$Forward != "",
            Reverse = df$Reverse != "", rep(TRUE, nrow(df)))
        data.frame(ID = df$ID[keep], Run = df$Run[keep],
            Constraint = rep(owner[i], sum(keep)),
            Value = suppressWarnings(as.numeric(as.character(df[[cols[i]]])))[
                keep],
            Direction = rep(direction, sum(keep)), stringsAsFactors = FALSE)
    })
    do.call(rbind, long)
}

#' Plot of the Values of Primer Properties
#'
#' A panel for each property, a dot for each primer, a box for each set, and
#' the allowed range as a shaded band. The same plot serves one set and
#' several.
#'
#' @param long Values in the form of \code{constraint_long}.
#' @param boundaries A list of the limits (\code{min} and/or \code{max}) of
#' the constraints.
#' @param highlight.set Sets to print in bold.
#' @param ncol The number of columns of panels.
#' @param show.points Whether to draw a dot for each value.
#' @param xlim Limits of the value axis, or \code{NULL}.
#' @return A \code{ggplot}, or \code{NULL} if there is nothing to show.
#' @keywords internal
constraint_value_plot <- function(long, boundaries, highlight.set = NULL,
    ncol = NULL, show.points = TRUE, xlim = NULL) {
    long <- long[!is.na(long$Value), , drop = FALSE]
    if (nrow(long) == 0) {
        return(NULL)
    }
    # the order of the settings, unknown constraints last
    ids <- unique(long$Constraint)
    ids <- ids[order(match(ids, names(boundaries)), ids, method = "radix")]
    labels <- constraint_axis_labels(ids)
    long$Panel <- factor(labels[match(long$Constraint, ids)], levels = labels)
    runs <- sort(unique(as.character(long$Run)), method = "radix")
    long$Run <- factor(as.character(long$Run), levels = rev(runs))
    limits <- lapply(ids, function(id) {
        b <- boundaries[[id]]
        data.frame(Panel = labels[ids == id],
            lo = if ("min" %in% names(b)) b[["min"]] else -Inf,
            hi = if ("max" %in% names(b)) b[["max"]] else Inf)
    })
    limits <- do.call(rbind, limits)
    limits$Panel <- factor(limits$Panel, levels = labels)
    at <- match(as.character(long$Panel), as.character(limits$Panel))
    inside <- long$Value >= limits$lo[at] & long$Value <= limits$hi[at]
    states <- c("Within the allowed range", "Outside")
    long$Allowed <- factor(ifelse(inside, states[1], states[2]),
        levels = states)
    single <- length(runs) == 1
    columns <- if (!is.null(ncol)) ncol else if (length(ids) == 1) 1 else 2
    where <- ggplot2::aes(x = .data[["Value"]], y = .data[["Run"]])
    band <- ggplot2::aes(xmin = .data[["lo"]], xmax = .data[["hi"]],
        ymin = -Inf, ymax = Inf)
    p <- ggplot2::ggplot(long, where)
    p <- p + ggplot2::geom_rect(data = limits, band, fill = "#E3EEF8",
        inherit.aes = FALSE)
    # the middle half of each set as a soft bar, without whiskers
    p <- p + ggplot2::geom_boxplot(outlier.shape = NA, coef = 0, width = 0.5,
        fill = "#CBD5DF", colour = NA)
    if (show.points) {
        shapes <- c(Forward = 16, Reverse = 17, Overall = 16)
        both <- all(c("Forward", "Reverse") %in% long$Direction)
        jitter <- ggplot2::position_jitter(width = 0, height = 0.17, seed = 1)
        dots <- ggplot2::aes(colour = .data[["Allowed"]],
            shape = .data[["Direction"]], alpha = .data[["Allowed"]],
            size = .data[["Allowed"]])
        # values inside the range are quiet, the ones outside are loud
        p <- p + ggplot2::geom_point(dots, position = jitter)
        p <- p + ggplot2::scale_size_manual(
            values = c("Within the allowed range" = 1.4, Outside = 2.4),
            guide = "none")
        p <- p + ggplot2::scale_alpha_manual(
            values = c("Within the allowed range" = 0.65, Outside = 1),
            guide = "none")
        shown <- if (both) c("Forward", "Reverse") else NULL
        p <- p + ggplot2::scale_shape_manual(values = shapes, name = NULL,
            breaks = shown)
    }
    p <- p +
        ggplot2::scale_colour_manual(values = c("#2B6CA3", "#A83240"),
            name = NULL, drop = FALSE) +
        ggplot2::facet_wrap(~Panel, scales = "free_x", ncol = columns) +
        ggplot2::labs(title = "Primer properties",
            subtitle = paste("Each dot is a primer; the shaded range is",
                "allowed", if (single) paste0("(", runs, ")") else ""),
            x = NULL, y = NULL) +
        theme_openprimer() +
        ggplot2::theme(legend.position = "top",
            legend.justification = "left",
            panel.grid.major.y = ggplot2::element_blank(),
            panel.spacing.x = grid::unit(24, "pt"),
            panel.spacing.y = grid::unit(18, "pt"),
            panel.grid.minor.x = ggplot2::element_blank(),
            panel.grid.major.x = ggplot2::element_line(colour = "grey92"))
    if (single) {
        p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank())
    }
    # with one set the labels are gone; the highlight must not bring them back
    if (length(highlight.set) != 0 && !single) {
        sel <- levels(long$Run) %in% highlight.set
        p <- p + ggplot2::theme(axis.text.y = ggplot2::element_text(
            face = ifelse(sel, "bold", "plain")))
    }
    if (length(xlim) != 0) {
        p <- p + ggplot2::coord_cartesian(xlim = xlim)
    }
    p
}

#' Place Labels next to Points without Overlap
#'
#' Chooses for every label one of four positions (right, left, above, below)
#' where it neither overlaps a label placed before, nor a point, nor leaves
#' the plot. The labels are placed in the order given.
#'
#' @param x,y The points.
#' @param labels The labels.
#' @param xlim,ylim The extent of the plot in data units.
#' @param char.width The width of a character, as a fraction of the plot
#' width.
#' @param height The height of a label, as a fraction of the plot height.
#' @return A data frame with the position of the label (\code{lx}, \code{ly})
#' and \code{hjust} and \code{vjust}, one row for each point; \code{far} says
#' that the label is away from its point; \code{x0}, \code{y0}, \code{x1},
#' \code{y1} are the box of the label as fractions of the plot. \code{lx} is
#' \code{NA} where there is no room for the label.
#' @keywords internal
place_labels <- function(x, y, labels, xlim, ylim, char.width = 0.0118,
    height = 0.048) {
    n <- length(x)
    nx <- (x - xlim[1]) / diff(xlim)
    ny <- (y - ylim[1]) / diff(ylim)
    width <- nchar(as.character(labels)) * char.width
    gap <- 0.018
    boxes <- matrix(NA_real_, nrow = 0, ncol = 4)
    out <- data.frame(lx = x, ly = y, hjust = 0, vjust = 0.5, far = FALSE,
        x0 = NA_real_, y0 = NA_real_, x1 = NA_real_, y1 = NA_real_)
    hit <- function(box, others) {
        if (nrow(others) == 0) {
            return(FALSE)
        }
        across <- box[1] < others[, 3] & box[3] > others[, 1]
        upon <- box[2] < others[, 4] & box[4] > others[, 2]
        any(across & upon)
    }
    # the points themselves are obstacles
    pts <- cbind(nx - 0.02, ny - 0.03, nx + 0.02, ny + 0.03)
    for (i in seq_len(n)) {
        cand <- list()
        for (far in c(1, 2.5, 4)) {
            g <- gap * far
            cand <- c(cand, list(
                right = c(nx[i] + g, ny[i] - height / 2,
                    nx[i] + g + width[i], ny[i] + height / 2),
                left = c(nx[i] - g - width[i], ny[i] - height / 2,
                    nx[i] - g, ny[i] + height / 2),
                above = c(nx[i] - width[i] / 2, ny[i] + g,
                    nx[i] + width[i] / 2, ny[i] + g + height),
                below = c(nx[i] - width[i] / 2, ny[i] - g - height,
                    nx[i] + width[i] / 2, ny[i] - g),
                upright = c(nx[i] + g, ny[i] + g,
                    nx[i] + g + width[i], ny[i] + g + height),
                upleft = c(nx[i] - g - width[i], ny[i] + g,
                    nx[i] - g, ny[i] + g + height),
                downright = c(nx[i] + g, ny[i] - g - height,
                    nx[i] + g + width[i], ny[i] - g),
                downleft = c(nx[i] - g - width[i], ny[i] - g - height,
                    nx[i] - g, ny[i] - g)))
        }
        obstacles <- rbind(boxes, pts[-i, , drop = FALSE])
        chosen <- NULL
        for (k in seq_along(cand)) {
            box <- cand[[k]]
            inside <- box[1] >= 0 && box[3] <= 1 && box[2] >= 0 && box[4] <= 1
            if (inside && !hit(box, obstacles)) {
                chosen <- k
                break
            }
        }
        if (is.null(chosen)) {
            # no room: the label is left out
            out$lx[i] <- NA_real_
            out$ly[i] <- NA_real_
            next
        }
        box <- cand[[chosen]]
        boxes <- rbind(boxes, box)
        # the label sits at its box: the anchor is the corner next to the point
        side <- names(cand)[chosen]
        out$far[i] <- chosen > 8
        out[i, c("x0", "y0", "x1", "y1")] <- box
        right <- grepl("right$", side)
        left <- grepl("left$", side)
        up <- grepl("^up|above", side)
        down <- grepl("^down|below", side)
        fx <- if (right) box[1] else if (left) box[3] else mean(box[c(1, 3)])
        fy <- if (up) box[2] else if (down) box[4] else mean(box[c(2, 4)])
        out$lx[i] <- xlim[1] + fx * diff(xlim)
        out$ly[i] <- ylim[1] + fy * diff(ylim)
        out$hjust[i] <- if (right) 0 else if (left) 1 else 0.5
        out$vjust[i] <- if (up) 0 else if (down) 1 else 0.5
    }
    out
}
