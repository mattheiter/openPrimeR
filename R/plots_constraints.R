#' Retrieve data for Constraint Deviations.
#'
#' @param constraint.df An evaluated object of class \code{Primers}.
#' @param constraint.settings A list with settings for the constraints
#' that are to be evalated.
#' @return A data frame providing primer-specific 
#' information on deviations of primer properties from
#' the desired properties.
#' @keywords internal
get_constraint_deviation_data <- function(constraint.df, constraint.settings) {
    if (length(constraint.df) == 0 || nrow(constraint.df) == 0) {
        return(NULL)
    }
    if (!is(constraint.df, "Primers")) {
        stop("Please input a valid primer data frame.")
    }
    constraints <- names(constraint.settings)
    if (length(constraints) == 0) {
        return(NULL)
    }
    con.idx <- get_constraint_value_idx(constraints, constraint.df)
    con.cols <- lapply(con.idx, function(x) names(constraint.df)[x])
    boundaries <- constraint.settings[constraints]
    constraints <- constraints_to_unit(constraints)
    ######
    # melt() reads out of bounds when given the S4 class itself
    plot.df <- melt(asS3(constraint.df), id.vars = c("ID"), 
        measure.vars = unlist(con.cols),
        variable.name = "Constraint", 
        value.name = "Value")
    # annotate plot.df with 'real constraint names'
    # Select only fw values for fw primers etc.
    fw.idx <- which(constraint.df$Forward != "")
    rev.idx <- which(constraint.df$Reverse != "")
    # determine whether an entry in plot df concerns forward or reverse primers or any type:
    plot.df$Direction <- ifelse(grepl("_fw", plot.df$Constraint), "Forward", 
                            ifelse(grepl("_rev", plot.df$Constraint), "Reverse", "Overall"))
    plot.df.fw <- plot.df[plot.df$Direction == "Forward" & plot.df$ID %in% constraint.df$ID[fw.idx],]
    plot.df.rev <- plot.df[plot.df$Direction == "Reverse" & plot.df$ID %in% constraint.df$ID[rev.idx],]
    plot.df <- rbind(plot.df.fw, plot.df.rev, plot.df[plot.df$Direction == "Overall",])
    con.names <- unlist(lapply(plot.df$Constraint, function(x) names(con.cols)[vapply(seq_along(con.cols), function(y) any(x %in% con.cols[[y]]), logical(1))]))
    plot.df$Constraint <- factor(con.names, levels = unique(con.names)[order(unique(con.names))])
    # convert to percentage deviations
    myfun <- function(value, con.name, constraint.settings) {
        con.name <- as.character(con.name)
        setting <- constraint.settings[[unique(con.name)]]
        newValue <- value
        if ("min" %in% names(setting) && !"max" %in% names(setting)) {
            idx <- which(value < setting["min"])
            newValue[idx] <- (value[idx] - setting["min"]) / abs(setting["min"])
            newValue[which(value >= setting["min"])] <- 0
        } else if ("max" %in% names(setting) && !"min" %in% names(setting)) {
            idx <- which(value > setting["max"])
            newValue[idx] <- (value[idx] - setting["max"]) / abs(setting["max"])
            newValue[which(value <= setting["max"])] <- 0
        } else if ("min" %in% names(setting) && "max" %in% names(setting)) {
            idx <- which(value < setting["min"])
            newValue[idx] <- (value[idx] - setting["min"]) / abs(setting["min"])
            idx <- which(value > setting["max"])
            newValue[idx] <- (value[idx] - setting["max"]) / abs(setting["max"])
            newValue[which(value >= setting["min"] & value <= setting["max"])] <- 0
        } else {
            warning("Could not transform values to deviations because min/max was missing.")
        }
        return(newValue)
    }
    df <- ddply(plot.df, c("ID", "Constraint", "Value"), here(summarize),            
                Deviation = myfun(substitute(Value), substitute(Constraint), 
                              constraint.settings))
    df$Run <- constraint.df$Run[1]
    return(df)
}
#' Histogram of Constraints.
#'
#' Plots a histogram of constraint values.
#'
#' @param primer.df Primer data frame, not necessarily a \code{Primers} object.
#' @param con.cols Constraint identifiers in \code{primer.df} to plot.
#' @param con.identifier Name of the constraint to plot.
#' @param boundaries List with constraint settings.
#' @param x.limits Interval limiting the extent of the x-axis.
#' @return A constraint histogram plot.
#' @keywords internal
plot_constraint_histogram <- function(primer.df, con.cols, con.identifier, boundaries = NULL, 
    x.limits = NULL) {

    if (length(primer.df) == 0 || length(con.cols) == 0 || length(con.identifier) == 0) {
        return(NULL)
    }
    if (any(unlist(lapply(con.cols, function(x) !x %in% colnames(primer.df))))) {
        return(NULL)
    }
    long <- constraint_long(primer.df, con.cols)
    # values that were not computed cannot be drawn: say how many
    p <- constraint_value_plot(long, boundaries, xlim = x.limits)
    if (!is.null(p) && any(is.na(long$Value))) {
        p <- p + ggplot2::labs(caption = paste(sum(is.na(long$Value)),
            "values that were not computed are not shown"))
    }
    return(p)
}

#' Retrieval of Evaluation Columns.
#'
#' Retrieves the evaluation columns by intersecting
#' the already evaluated constraints in \code{primer.data}
#' as well as the constraints specified in input constraint settings.
#'
#' @param primer.data A list with \code{Primers} objects.
#' @param constraint.settings A list with constraint settings.
#' @return A character vector with EVAL-columns.
#' @keywords internal
get_eval_cols <- function(primer.data, constraint.settings) {
    available.cols <- unique(unlist(lapply(primer.data, function(x) 
                            colnames(x)[grep("^EVAL_", colnames(x))])))
    eval.names <- gsub("^EVAL_", "", available.cols)
    eval.cols <- intersect(eval.names, names(constraint.settings))
    if (length(eval.cols) != 0) {
        eval.cols <- paste0("EVAL_", eval.cols)
    }
    return(eval.cols)
}

#' Primer Set Statistics
#'
#' Creates an overview of all primer set constraint values.
#'
#' @param primer.df Primer data frame.
#' @param mode.directionality Direction of primers.
#' @param lex.seq Template data frame.
#' @return A data frame with statistics.
#' @keywords internal
primer_set_parameter_stats <- function(primer.df, mode.directionality, lex.seq) {
    # compute summary stats of an evaluated primer set check which stats are
    # available
    if (length(primer.df) == 0 || nrow(primer.df) == 0) {
        return(NULL)
    }
    used.measure <- "IQR"  # IQR (inter-quartile range) or CI (confidence interval)
    primer.df <- with_eval_flags(primer.df)
    eval.col.names <- colnames(primer.df)[grep("^EVAL_", colnames(primer.df))]
    eval.cols <- gsub("EVAL_", "", eval.col.names)
    # sets saved with version 1 may carry evaluations of removed constraints
    eval.cols <- setdiff(eval.cols, removed.settings)
    col.idx <- get_constraint_value_idx(eval.cols, primer.df)
    if (length(col.idx) == 0) {
        warning("No properties available to display stats for: ", primer.df$Run[1],
            ". Run check_constraints(primers, templates, settings) first.",
            call. = FALSE)
        return(NULL)
    }
    val.name <- lapply(col.idx, function(x) colnames(primer.df)[x])
    # use frontend identifiers for columns:
    names(val.name) <- constraints_to_unit(names(val.name), use.unit = FALSE)
    single.idx <- which(vapply(val.name, function(x) length(x) == 1, logical(1)))
    double.idx <- which(vapply(val.name, function(x) length(x) == 2, logical(1)))
    # select which direction features to show:
    sel.cols <- val.name[single.idx] # always show features for both directions
    # select by directionality
    if (mode.directionality == "fw") {
        fw.cols <- lapply(seq_along(double.idx), function(x) val.name[[double.idx[x]]][1])
        names(fw.cols) <- names(double.idx)
        sel.cols <- c(sel.cols, fw.cols)
    } else if (mode.directionality == "rev") {
        rev.cols <- lapply(seq_along(double.idx), function(x) val.name[[double.idx[x]]][2])
        names(rev.cols) <- names(double.idx)
        sel.cols <- c(sel.cols, rev.cols) 
    } else { # all columns
        sel.cols <- val.name
    }
    sel.cols <- unlist(sel.cols)  # columns where we can extract the values / create statistics
    names(sel.cols) <- gsub(" ", "_", names(sel.cols)) # gaps are ugly in data frame ..
    sel.cols <- sel.cols[sel.cols %in% colnames(primer.df)]
    nbr.primers <- nrow(primer.df)
    if (used.measure == "CI") {
        # CI not so appropriate here imo
        means <- ddply(asS3(primer.df)[, sel.cols], .(), numcolwise(mean, na.rm = TRUE))[-1]
        sds <- ddply(asS3(primer.df)[, sel.cols], .(), numcolwise(sd))[-1]  # numcolwise leads to problems with read.csv with NA entries when field is not converted to numeric by read.csv function
        na.idx <- which(is.na(sds))
        if (length(na.idx) != 0) {
            sds[na.idx] <- 0
        }
        error <- qnorm(0.975) * sds/sqrt(nbr.primers)
        conf.left <- round(means - error, 2)
        conf.right <- round(means + error, 2)
        entries <- paste("[", conf.left, ",", conf.right, "]", sep = "")
    } else if (used.measure == "IQR") {
        IQR.data <- ddply(asS3(primer.df)[, sel.cols], .(), numcolwise(quantile, na.rm = TRUE))[-1]
        IQR.l <- IQR.data[2, ]  # 1st quantile
        IQR.r <- IQR.data[4, ]  # 3rd quantile
        entries <- paste("[", round(IQR.l, 2), ",", round(IQR.r, 2), "]", sep = "")
    } else {
        stop("Unknown measure for creating primer stats!")
    }
    #num.cols <- sapply(sel.cols, function(x) is.numeric(primer.df[, x]))
    entry.df <- do.call(cbind, as.list(entries))
    colnames(entry.df) <- names(sel.cols)
    if (length(lex.seq) != 0) {
        cvg.info <- get_cvg_ratio(primer.df, lex.seq)
        cvg <- paste0(round(cvg.info, 4) * 100, "%")
        nbr.total <- nrow(lex.seq)
        nbr.covered <- attr(cvg.info, "no_covered")
        cvg <- paste(nbr.covered, " of ", nbr.total, " (", cvg, ")", sep = "")
    } else {
        cvg <- NA
    }
    # other features from strings: cvg constraints (efficiency, annealing), mismatches, binding
    #######
    # binding range:
    #####
    binding.pos.fw <- binding_range_text(primer.df, "fw", lex.seq)
    binding.pos.rev <- binding_range_text(primer.df, "rev", lex.seq)
    binding.df <- data.frame(Binding_Range_fw = binding.pos.fw, Binding_Range_rev = binding.pos.rev,
                             stringsAsFactors = FALSE)
    # mismatches and free energies of the binding sites
    string.res <- list()
    if (!is.null(set_sites(primer.df, lex.seq))) {
        directions <- if (mode.directionality == "both") {
            c("fw", "rev")
        } else {
            mode.directionality
        }
        for (direction in directions) {
            name <- paste0("Nbr_of_mismatches_", direction)
            string.res[[name]] <- string_to_IQR(
                mismatch_values(primer.df, direction, lex.seq))
        }
        energies <- site_energies(primer.df, lex.seq)
        if (any(nzchar(energies))) {
            string.res[["annealing_DeltaG"]] <- string_to_IQR(energies)
        }
    }
    string.df <- data.frame(matrix(nrow = 1, ncol = 0))
    if (length(string.res) > 0) {
        string.df <- do.call(cbind, string.res)
        colnames(string.df) <- names(string.res)
    }
    all.entries <- data.frame(cbind(Template_Coverage = cvg, 
                                  Nbr_Primers = nbr.primers, 
                                  binding.df,
                                  string.df, 
                                  entry.df, stringsAsFactors=FALSE), 
                    stringsAsFactors = FALSE)
    # select only non-NA columns
    sel.cols <- apply(all.entries, 2, function(x) any(!is.na(x)))
    all.entries  <- all.entries[, sel.cols]
    #print("set stats:")
    #print(all.entries)
    return(all.entries)
}
# The templates that the sites of primers are read for: those of their
# evaluation, else the ones given.
site_templates <- function(primer.df, templates = NULL) {
    state <- evaluation_state(primer.df)
    if (!is.null(state)) state$templates else templates
}

# The sites that cover templates, one per primer, template and direction, from
# the evaluation of the primers (or the columns of a saved object of version
# 1); NULL without a source.
set_sites <- function(primer.df, templates = NULL) {
    templates <- site_templates(primer.df, templates)
    if (is.null(templates)) {
        return(NULL)
    }
    mismatch_sites(primer.df, templates)
}

# The numbers of mismatches of the sites of one direction, comma-separated.
mismatch_values <- function(primer.df, direction, templates = NULL) {
    sites <- set_sites(primer.df, templates)
    paste(sites$Number_of_mismatches[sites$Direction == direction],
        collapse = ",")
}

# The free energies of annealing of the sites that cover templates,
# comma-separated (the lower one for a pair).
site_energies <- function(primer.df, templates = NULL) {
    templates <- site_templates(primer.df, templates)
    events <- if (is.null(templates)) NULL else site_events(primer.df, templates)
    if (is.null(events)) {
        return("")
    }
    values <- event_value_columns(events, primer.df, templates)
    paste(values$annealing_DeltaG[nzchar(values$annealing_DeltaG)],
        collapse = ",")
}

# The interquartile range of the binding positions of one direction, relative
# to the allowed region of the templates, as text such as "[-30,+5]"; NA where
# there are no sites. From the columns of version 1 where the primers have
# them, else from the evaluation.
binding_range_text <- function(primer.df, direction, templates = NULL) {
    templates <- site_templates(primer.df, templates)
    sites <- set_sites(primer.df, templates)
    if (is.null(sites) || !any(sites$Direction == direction)) {
        return(NA)
    }
    regions <- binding_regions_from_sites(sites, primer.df, templates,
        direction, direction)
    values <- c(regions$Start, regions$End)
    range <- stats::quantile(values)
    range <- c(range[2], range[4])
    signed <- ifelse(range <= 0, as.character(range), paste0("+", range))
    paste0("[", paste0(signed, collapse = ","), "]")
}
#' Conversion of Comma-Separated String to IQR String
#'
#' @param string.values A vector of comma-separated numeric strings.
#' @return The IQR corresponding to the input string.
#' @keywords internal
string_to_IQR <- function(string.values) {
    quant <- lapply(strsplit(string.values, split = ","), function(x) quantile(as.numeric(x), na.rm = TRUE))
    IQR <- lapply(quant, function(x) c(x[2], x[4]))
    entries <- unlist(lapply(IQR, function(x) if (all(is.na(x))) {""} else {paste0("[", paste0(round(x, 2), collapse = ","), "]")}))
    return(entries)
}
#' Plot the Distribution of Constraint Values
#'
#' Plots the values of the primers for the physicochemical constraints, with the
#' desired ranges of the settings.
#'
#' @param primers Either a single \code{Primers} object with evaluated primer
#' coverage
#' or a list containing such \code{Primers} objects.
#' @param settings An object of class \code{DesignSettings} containing
#' the constraints to be considered.
#' The path or the name of a settings file works too; without settings, the
#' stored configuration of \code{setup_wizard} or else the settings shipped with
#' the package are used, and a message says which.
#' @param active.constraints A character vector containing the identifiers
#' to be considered for plotting. By default, \code{active.constraints} is
#' \code{NULL} such that all computed constraints found in \code{settings} are
#' plotted.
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
#' @rdname plot_constraint
#' @name plot_constraint
#' @aliases plot_constraint
#' @return \code{plot_constraint} returns a plot showing the distribution of primer properties.
#' @export
#' @include primers.R settings.R
#' @examples
#' 
#' # Plot histogram of constraints for a single primer set
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- check_constraints(primer.df, template.df, settings)
#' p <- plot_constraint(primer.df, settings, 
#'                      active.constraints = c("gc_clamp", "gc_ratio"))
#' # Compare constraints across multiple primer sets
#' data(Comparison)
#' primer.data <- Comparison$primers
#' template.data <- Comparison$templates
#' settings <- Comparison$settings
#' template.data <- template.data[1:5]
#' primer.data <- Map(check_constraints, primer.data[1:5], template.data,
#'                    MoreArgs = list(settings = settings))
#' p.cmp <- plot_constraint(primer.data[1:3], settings, 
#'                          active.constraints = c("gc_clamp", "gc_ratio"))
setGeneric("plot_constraint", 
    function(primers, settings = NULL, active.constraints = names(constraints(settings)), ...) {
        given <- unpack_design(primers, NULL, settings)
        primers <- given$primers
        settings <- use_settings(given$settings)
        if (is(settings, "DesignSettings")) {
            # use only the constraints that are defined in the settings
            active.constraints <- active.constraints[active.constraints %in% names(constraints(settings))]
        } else {
            # no settings available -> trust that the input is ok for now
        }
        primers <- without_partners(primers)
        standardGeneric("plot_constraint")
})
# The Tm spread is a property of the set, covered by the Tm range of its
# primers: it is left out when other constraints are plotted with it.
without_set_property <- function(constraints) {
    if (length(constraints) > 1) {
        constraints <- setdiff(constraints, "melting_temp_diff")
    }
    constraints
}

#' Histogram of Constraint Values.
#'
#' Plots a histogram of constraint values.
#'
#' @param primers An evaluated object of class \code{Primers}.
#' @param settings A \code{DesignSettings} object containing the
#' settings for the constraints to be plotted. 
#' @param active.constraints Identifiers of constraints to be plotted.
#' provided settings are used to visualize the desired ranges of constraints.
#' If \code{active.constraints} is not provided, the plotting method
#' will automatically try to plot all constraints defined in \code{settings}.
#' @return A histogram of constraint values for the properties specified by
#' \code{constraints}.
#' @keywords internal
setMethod("plot_constraint", 
    signature(primers = "Primers"), 
    function(primers, settings, active.constraints) {
        require_packages("ggplot2", "plotting")

    if (length(primers) == 0 || nrow(primers) == 0 || length(active.constraints) == 0) {
        return(NULL)
    }
    if (!is(primers, "Primers")) {
        stop("Please input a 'Primers' object for 'primers'.")
    }
    active.constraints <- without_set_property(active.constraints)
    con.idx <- get_constraint_value_idx(active.constraints, primers)
    con.cols <- lapply(con.idx, function(x) names(primers)[x])
    if (length(settings) != 0 && is(settings, "DesignSettings")) {
        boundaries <- constraints(settings)[active.constraints]
    } else {
        boundaries <- NULL
    }
    constraints <- constraints_to_unit(active.constraints)
    p <- plot_constraint_histogram(primers, con.cols, constraints, boundaries)
    return(p)
})

#' Boxplot for Comparing Constraints.
#'
#' Creates a boxplot visualizing the physicochemical properties
#' of multiple primer sets. 
#'
#' @param primers List with evaluated objects of class \code{Primers}. 
#' Each list element corresponds to a single primer set.
#' @param settings A \code{DesignSettings} object containing
#' the constraints to be plotted.
#' @param active.constraints The names of the constraints to be plotted.
#' @param highlight.set Identifiers of primer sets to be highlighted.
#' @param nfacets A numeric providing the number of facet columns to show.
#' By default \code{nfacets} is \code{NULL} such that the number of 
#' facet columns is chosen automatically.
#' @return Boxplot comparing the values of the properties specified 
#' by \code{constraints}.
#' @keywords internal
setMethod("plot_constraint", 
    signature(primers = "list"), 
    function(primers, settings, active.constraints,
             highlight.set = NULL, nfacets = NULL) {
        require_packages("ggplot2", "plotting")
    if (length(primers) == 0 || length(active.constraints) == 0) {
        return(NULL)
    }
    active.constraints <- without_set_property(active.constraints)
    #print("nfacets plot_constraint()")
    #print(nfacets)
    # check type of primers
    primer.classes <- vapply(primers, function(x) class(x)[1], character(1))
    if (any(primer.classes != "Primers")) {
        stop("Please check whether all supplied primers have the right type.")
    }
    if (length(settings) != 0 && is(settings, "DesignSettings")) {
        boundaries <- constraints(settings)[active.constraints]
    } else {
        boundaries <- NULL
    }
    # consider all constraints that are contained at least once in any of the primer data
    con.cols <- lapply(seq_along(primers), function(x) {
        idx <- get_constraint_value_idx(active.constraints, primers[[x]])
        lapply(idx, function(i) colnames(primers[[x]])[i])
    })
    con.cols <- unlist(con.cols, recursive = FALSE)
    con.cols <- con.cols[!duplicated(names(con.cols))]
    constraints <- constraints_to_unit(active.constraints)
    p <- plot_primer_comparison_box(primers, constraints, 
            con.cols, boundaries, highlight.set = highlight.set,
            nfacets = nfacets)
    return(p)
})

#' Plot How Many Primers Fulfill the Constraints
#'
#' Plots the share of primers that fulfill each constraint of the settings, for
#' one or several primer sets.
#'
#' @param primers Either a single \code{Primers} object with evaluated primer
#' coverage
#' or a list containing such \code{Primers} objects.
#' @param settings An object of class \code{DesignSettings} containing
#' the constraints to be considered.
#' The path or the name of a settings file works too; without settings, the
#' stored configuration of \code{setup_wizard} or else the settings shipped with
#' the package are used, and a message says which.
#' @param active.constraints A character vector containing the identifiers
#' to be considered for plotting. By default, \code{active.constraints} is
#' \code{NULL} such that all computed constraints found in \code{settings} are
#' plotted.
#' @param plot.p.vals An optional logical argument indicating whether
#' p-values computed via \code{\link{primer_significance}} should be annotated
#' in the plot. The default is \code{FALSE}.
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
#' @rdname plot_constraint_fulfillment
#' @name plot_constraint_fulfillment
#' @aliases plot_constraint_fulfillment
#' @return \code{plot_constraint_fulfillment} returns a plot indicating the constraints that are fulfilled by the input primers.
#' @export
#' @include primers.R settings.R
setGeneric("plot_constraint_fulfillment", 
    function(primers, settings = NULL, active.constraints = names(constraints(settings)), 
             plot.p.vals = FALSE, ...) {
        given <- unpack_design(primers, NULL, settings)
        primers <- given$primers
        settings <- use_settings(given$settings)
        primers <- without_partners(primers)
        standardGeneric("plot_constraint_fulfillment")
})
#' Deviation of Every Primer and Constraint
#'
#' @param primers A \code{Primers} object with the constraint values.
#' @param constraint.settings The constraints.
#' @param id The identifiers of the primers, one for each tile.
#' @param constraint The constraints (\code{factor}), one for each tile.
#' @return The relative deviation from the limit for each tile (negative below
#' the lower limit, positive above the upper one), \code{NA} if unknown. A
#' primer with two values (forward and reverse) gets the larger deviation.
#' @keywords internal
tile_deviations <- function(primers, constraint.settings, id, constraint) {
    dev <- tryCatch(get_constraint_deviation_data(primers, constraint.settings),
        error = function(e) NULL, warning = function(w) NULL)
    if (is.null(dev) || nrow(dev) == 0) {
        return(rep(NA_real_, length(id)))
    }
    key <- paste(dev$ID, dev$Constraint, sep = "\r")
    worst <- tapply(dev$Deviation, key, function(x) x[which.max(abs(x))])
    unname(worst[paste(id, as.character(constraint), sep = "\r")])
}

#' Steps of the Distance past a Limit
#'
#' @param outcome \code{Passed} or \code{Failed} for each tile.
#' @param deviation The relative deviation of each tile.
#' @return A factor: \code{Passed} and the four steps of the distance past the
#' limit. A failed tile with unknown deviation is in the first step.
#' @keywords internal
deviation_shade <- function(outcome, deviation) {
    size <- abs(deviation)
    size[is.na(size)] <- 0
    steps <- c("Passed", "up to 10%", "10-25%", "25-50%", "over 50%")
    shade <- cut(size, c(-Inf, 0.1, 0.25, 0.5, Inf), labels = steps[-1])
    shade <- as.character(shade)
    shade[outcome != "Failed"] <- "Passed"
    factor(shade, levels = steps)
}

deviation_colors <- function() {
    c(Passed = "#9DBFDD", "up to 10%" = "#F4C7C0", "10-25%" = "#E58A82",
        "25-50%" = "#C0433D", "over 50%" = "#7F1626")
}

deviation_text_colors <- function() {
    c(Passed = "grey10", "up to 10%" = "grey10", "10-25%" = "grey10",
        "25-50%" = "white", "over 50%" = "white")
}

#' Text of a Relative Deviation
#'
#' @param x Relative deviations.
#' @return For example \code{"-23\%"} or \code{"+8\%"}; \code{"<1\%"} for a
#' tiny deviation and \code{">+999\%"} for very large ones.
#' @keywords internal
format_deviation <- function(x) {
    percent <- round(100 * x)
    sign <- ifelse(percent > 0, "+", "\u2212")
    out <- paste0(sign, abs(percent), "%")
    out[!is.na(x) & percent == 0] <- "<1%"
    huge <- !is.na(x) & abs(percent) > 999
    out[huge] <- paste0(ifelse(percent[huge] > 0, ">+", "<\u2212"), "999%")
    out[is.na(x)] <- ""
    out
}

#' Overview of Constraint Fulfillment.
#'
#' Plots an overview of which primers passed the filtering constraints and which
#' primers did not.
#'
#' @param primers A \code{Primers} object.
#' @param settings A \code{DesignSettings} object.
#' @param active.constraints The identifiers of constarints to be plotted for fulfillment.
#' @param plot.p.vals Show p-value from Fisher's exact test 
#' for the significance
#' of primer constraint fulfillment in comparison to reference
#' primer sets.
#' @param deviation Whether to shade failed tiles by how far the value is
#' outside the limit and to print the deviation in them.
#' @return A data frame with statistics on fulfilled constraints.
#' @keywords internal
setMethod("plot_constraint_fulfillment", 
    signature(primers = "Primers"),
    function(primers, settings, active.constraints, plot.p.vals = TRUE,
        deviation = TRUE) {
        require_packages("ggplot2", "plotting")
    if (length(primers) == 0 || nrow(primers) == 0) {
        return(NULL)
    }
    if (!is(primers, "Primers")) {
        stop("Please input a valid primer data frame.")
    }
    if (!is(settings, "DesignSettings")) {
        stop("Please provide a 'DesignSettings' object for 'settings'.")
    }
    constraint.settings <- constraints(settings)[names(constraints(settings)) %in% active.constraints]
    constraint.df <- asS3(with_eval_flags(primers))
    # use available EVAL column data
    eval.cols <- get_eval_cols(list(constraint.df), constraint.settings)
    if (length(eval.cols) == 0) {
        # nothing to plot
        return(NULL)
    }
    active.constraints <- names(constraint.settings)
    # re-evaluate primer.data and use constraint.settings constraints
    mode.directionality <- get_analysis_mode(constraint.df)
    eval.df <- eval_constraints(constraint.df, 
                        constraint.settings, active.constraints,
                        mode.directionality, constraint.df)
    constraint.df <- update.constraint.values(constraint.df, eval.df)
    title <- "Primer quality control"
    subtitle <- "Constraints that each primer passes or fails"
    caption <- NULL
    if (plot.p.vals) {
        # compute p-vals
        # the Tm spread is not a constraint of a primer (it is dropped below)
        p.data <- without_deprecation(
            primer_significance(constraint.df, active.constraints =
                setdiff(active.constraints, "melting_temp_diff")))
        if (length(p.data) != 0) {
            p.val <- as.numeric(p.data)
            caption <- paste0("Fisher's exact test against reference primer ",
                "sets: p = ", format(p.val, scientific = TRUE, digits = 2))
        }
    }
    # the Tm spread is a property of the set, not of a primer; the Tm range
    # constraint covers it for the primers
    eval.cols <- setdiff(eval.cols, "EVAL_melting_temp_diff")
    if (length(eval.cols) == 0) {
        return(NULL)
    }
    state <- plot_state_colors()
    color.set <- c("#9DBFDD", "#A83240")
    names(color.set) <- c("Passed", "Failed")
    eval.df <- data.frame(constraint.df[, eval.cols, drop = FALSE])
    if (all(do.call(c, eval.df), na.rm = TRUE)) {
        # all TRUE?
        colors <- color.set[1]
    } else if (!any(do.call(c, eval.df), na.rm = TRUE)) {
        # all FALSE?
        colors <- color.set[2]
    } else {
        colors <- color.set
    }
    passed.name <- "Passed"
    failed.name <- "Failed"
    eval.df[eval.df == TRUE] <- passed.name  # blue
    eval.df[eval.df == FALSE] <- failed.name  # grey
    eval.df <- cbind(Identifier = constraint.df$Identifier, ID = constraint.df$ID, 
                    eval.df, stringsAsFactors = TRUE)
    colnames(eval.df) <- gsub("EVAL_", "", colnames(eval.df))
    eval.m <- melt(eval.df, c("ID", "Identifier"), variable.name = "Constraint", 
        value.name = "Outcome")
    # sort columns by name
    levels <- unique(eval.m$Constraint)[order(as.character(unique(eval.m$Constraint)))]
    eval.m$Constraint <- factor(eval.m$Constraint, 
                         levels = levels)
    constraint.names <- unlist(constraints_to_unit(levels(eval.m$Constraint), FALSE))
    xlab <- "Constraint"
    ylab <- "Primer"
    nbr.constraints <- length(unique(eval.m$Constraint))
    primer.order <- unique(as.character(constraint.df$ID))
    raw.id <- as.character(eval.m$ID)
    eval.m$ID <- factor(short_ids(raw.id),
        levels = unique(short_ids(primer.order)))
    n.primers <- nlevels(eval.m$ID)
    x.labels <- gsub("\n", " ", constraint_labels(
        levels(eval.m$Constraint), constraint.names))
    p <- ggplot2::ggplot(eval.m, ggplot2::aes(x = .data[["Constraint"]],
        y = .data[["ID"]]))
    if (deviation) {
        eval.m$Deviation <- tile_deviations(primers, constraint.settings,
            raw.id, eval.m$Constraint)
        eval.m$Shade <- deviation_shade(eval.m$Outcome, eval.m$Deviation)
        eval.m$Text <- ifelse(eval.m$Outcome == "Failed" &
            !is.na(eval.m$Deviation) & eval.m$Deviation != 0,
            format_deviation(eval.m$Deviation), "")
        fills <- deviation_colors()
        p <- ggplot2::ggplot(eval.m, ggplot2::aes(x = .data[["Constraint"]],
                y = .data[["ID"]])) +
            ggplot2::geom_tile(ggplot2::aes(fill = .data[["Shade"]]),
                colour = "white", linewidth = if (n.primers > 40) 0.3 else 0.8) +
            ggplot2::scale_fill_manual(values = fills, drop = FALSE,
                name = "Past the limit by",
                guide = ggplot2::guide_legend(nrow = 1))
        if (n.primers <= 40) {
            p <- p + ggplot2::geom_text(ggplot2::aes(label = .data[["Text"]],
                colour = .data[["Shade"]]), size = 3, show.legend = FALSE) +
                ggplot2::scale_colour_manual(values = deviation_text_colors())
        }
    } else {
        p <- p + ggplot2::geom_tile(ggplot2::aes(fill = .data[["Outcome"]]),
                colour = "white", linewidth = if (n.primers > 40) 0.3 else 0.8) +
            ggplot2::scale_fill_manual(values = colors, name = NULL,
                breaks = c("Passed", "Failed"))
    }
    p <- p +
        ggplot2::labs(title = title, subtitle = subtitle, caption = caption,
            x = NULL, y = NULL) +
        ggplot2::scale_x_discrete(position = "top", labels = x.labels) +
        # top primer should be the first entry in the plot
        ggplot2::scale_y_discrete(limits = rev(levels(eval.m$ID))) +
        ggplot2::coord_cartesian(clip = "off") +
        theme_openprimer() +
        ggplot2::theme(panel.grid = ggplot2::element_blank(),
            axis.text.x = ggplot2::element_text(size = 10, angle = 45,
                hjust = 0, vjust = 0),
            legend.position = "top", legend.justification = "left",
            plot.margin = grid::unit(c(5, 60, 5, 5), "pt"),
            legend.text = ggplot2::element_text(size = 10),
            legend.title = ggplot2::element_text(size = 10, face = "bold"),
            legend.key.size = grid::unit(0.5, "cm"))
    return(p)
})
#' Cells of the Comparison of Constraint Fulfillment
#'
#' @param ratios The data frame of \code{prepare_constraint_plot} with
#' \code{Run}, \code{Constraint} and \code{Ratio}, including the
#' constraint \code{all}.
#' @return A data frame with a row for each set and constraint: \code{Run}
#' (a factor, the sets with the most primers passing everything first),
#' \code{Label} (a factor, the hardest constraint first, the overall row in
#' the part \code{Overall}), \code{Ratio}, \code{Text} and \code{Dark}
#' (whether the text on the tile has to be white).
#' @keywords internal
fulfillment_matrix <- function(ratios) {
    cells <- data.frame(Run = as.character(ratios$Run),
        Constraint = as.character(ratios$Constraint), Ratio = ratios$Ratio,
        stringsAsFactors = FALSE)
    overall <- cells$Constraint == "all"
    mean.ratio <- tapply(cells$Ratio[!overall], cells$Constraint[!overall],
        mean)
    hardest <- names(mean.ratio)[order(mean.ratio, names(mean.ratio),
        method = "radix")]
    names.of <- unlist(constraints_to_unit(hardest, FALSE))
    labels <- constraint_labels(hardest, names.of)
    overall.label <- "All constraints"
    cells$Label <- ifelse(overall, overall.label,
        labels[match(cells$Constraint, hardest)])
    cells$Part <- ifelse(overall, "Overall", "Constraints")
    # the sets that pass most come first
    by.set <- cells$Ratio[overall][match(unique(cells$Run),
        cells$Run[overall])]
    runs <- unique(cells$Run)[order(-by.set, unique(cells$Run),
        method = "radix")]
    cells$Run <- factor(cells$Run, levels = runs)
    # top to bottom: the hardest constraint first, the overall row last
    cells$Label <- factor(cells$Label, levels = rev(c(labels, overall.label)))
    cells$Part <- factor(cells$Part, levels = c("Constraints", "Overall"))
    cells$Text <- paste0(round(100 * cells$Ratio), "%")
    cells$Dark <- factor(cells$Ratio < 0.35, levels = c(FALSE, TRUE))
    cells
}

#' Comparison of Evaluation Results.
#'
#' Plots the percentage of primers fulfilling the specified
#' constraints for multiple primer sets.
#'
#' @param primers A list of \code{Primers} objects.
#' @param settings A \code{DesignSettings} object.
#' @param active.constraints The identifiers of constarints to be plotted for fulfillment.
#' @param plot.p.vals Whether p-values from Fisher's exact test
#' should be annotated for every primer set.
#' @param ncol The number of columns for facet wrap.
#' @param highlight.set Identifiers of primer sets to be highlighted.
#' @return Plot indicating the ratio of primers
#' fulfilling the constraints specified in \code{constraint.settings}
#' for each primer set in \code{primers}. 
#' @keywords internal
setMethod("plot_constraint_fulfillment", 
    signature(primers = "list"),
    function(primers, settings, active.constraints, 
             plot.p.vals = FALSE, ncol = 2, highlight.set = NULL) {
        require_packages("ggplot2", "plotting")

    constraint.settings <- constraints(settings)[names(constraints(settings)) %in% active.constraints]
    # the Tm spread of a set is covered by the Tm range of its primers
    new.df <- prepare_constraint_plot(primers, constraint.settings,
        plot.p.vals, all.row = TRUE, drop = "melting_temp_diff")
    if (length(new.df) == 0) {
        # no constraint to plot
        return(NULL)
    }
    if (length(highlight.set) != 0) {
        # check whether highlight set is specified correctly
        # the names of the sets without the p value that may follow
        m <- match(highlight.set, sub(" \\(p-val.*$", "", new.df$Run))
        na.idx <- which(is.na(m))
        if (length(na.idx) != 0) {
            msg <- paste("Highlight set not available in data:",
                paste(highlight.set[na.idx], collapse = ","))
            warning(msg)
            highlight.set <- highlight.set[!is.na(m)]
        }
    }
    cells <- fulfillment_matrix(new.df)
    runs <- levels(cells$Run)
    show.text <- length(runs) <= 14
    ratio.colors <- c("#7F1626", "#E58A82", "#F6E3DF", "#9DBFDD")
    p <- ggplot2::ggplot(cells, ggplot2::aes(x = .data[["Run"]],
            y = .data[["Label"]])) +
        ggplot2::geom_tile(ggplot2::aes(fill = .data[["Ratio"]]),
            colour = "white", linewidth = 0.8) +
        ggplot2::scale_fill_gradientn(colours = ratio.colors,
            values = c(0, 0.4, 0.7, 1), limits = c(0, 1),
            labels = percent_labels, name = "Primers passing",
            guide = ggplot2::guide_colourbar(barwidth = 8, barheight = 0.6,
                title.position = "left", title.vjust = 0.8)) +
        ggplot2::scale_x_discrete(position = "top") +
        ggplot2::facet_grid(Part ~ ., scales = "free_y", space = "free_y") +
        ggplot2::labs(title = "Primer quality control by set",
            subtitle = "Share of the primers of each set that pass a constraint",
            x = NULL, y = NULL) +
        ggplot2::coord_cartesian(clip = "off") +
        theme_openprimer() +
        ggplot2::theme(panel.grid = ggplot2::element_blank(),
            strip.text = ggplot2::element_blank(),
            panel.spacing.y = grid::unit(10, "pt"),
            axis.text.x = ggplot2::element_text(size = 10, angle = 45,
                hjust = 0, vjust = 0),
            plot.margin = grid::unit(c(5, 60, 5, 5), "pt"),
            legend.position = "top", legend.justification = "left")
    if (show.text) {
        p <- p + ggplot2::geom_text(ggplot2::aes(label = .data[["Text"]],
            colour = .data[["Dark"]]), size = 3.2, show.legend = FALSE) +
            ggplot2::scale_colour_manual(values = c("grey10", "white"))
    }
    if (length(highlight.set) != 0) {
        plain <- sub(" \\(p-val.*$", "", as.character(cells$Run))
        marked <- cells[plain %in% highlight.set, ]
        p <- p + ggplot2::geom_tile(data = marked, fill = NA,
            colour = "black", linewidth = 1)
    }
    return(p)
})
#' @rdname Plots
#' @name Plots
#' @aliases plot_cvg_constraints
#' @return \code{plot_cvg_constraints} returns a plot showing the distribution of the coverage constraint values.
#' @export
#' @include primers.R settings.R
setGeneric("plot_cvg_constraints", 
    function(primers, settings, active.constraints = names(cvg_constraints(settings)), ...) {
        deprecate_v2("'plot_cvg_constraints'", "openPrimeR 2 merges this plot into other views.")
        if (!is(settings, "DesignSettings")) {
            stop("'settings' should be of class 'DesignSettings'.")
        }
        primers <- without_partners(primers)
        standardGeneric("plot_cvg_constraints")
})

#' Histogram of Coverage Constraints.
#'
#' Plots a histogram of coverage constraint values.
#'
#' @param primers A \code{Primers} object.
#' @param settings A \code{DesignSettings} object.
#' @param active.constraints Names of coverage constraints to be plotted.
#' @return A plot of coverage constraints.
#' @keywords internal
setMethod("plot_cvg_constraints", 
    signature(primers = "Primers"),
    function(primers, settings, active.constraints) {
        require_packages("ggplot2", "plotting")

    if (!is(primers, "Primers")) {
        stop("'primers' should be of class 'Primers'.")
    }
    if (nrow(primers) == 0) {
        # nothing to plot
        return(NULL)
    }
    cvg.constraints <- cvg_constraints(settings)
    # select only the constraints from the settings that should be plotted
    con.columns <- names(cvg.constraints)[names(cvg.constraints) %in% active.constraints]
    # select only the available constraints
    con.columns <- con.columns[con.columns %in% colnames(primers)]
    if (length(con.columns) == 0) {
        warning("No coverage constraint data available for plotting.")
        return(NULL)
    }
    con.identifier <- constraints_to_unit(con.columns, use.unit = FALSE)
    boundaries <- cvg.constraints[con.columns]
    # prepare every cvg constraint for plotting:
    dfs <- vector("list", length(con.columns))
    for (i in seq_along(con.columns)) {
        con.cols <- con.columns[i]
        res <- strsplit(primers[, con.cols] , split = ",")
        res <- data.frame(as.numeric(unlist(res)))
        colnames(res) <- con.cols
        dfs[[i]] <- res
    }
    # output: data frame with number of rows <=> nbr of total cvg events
    out.df <- asS3(do.call(rbind, lapply(seq_len(nrow(primers)), function(x) primers[rep(x, primers$primer_coverage[x])])))
    con.df <- do.call(cbind, dfs)
    out.df[, con.columns] <- con.df
    out.con.columns <- as.list(con.columns)
    names(out.con.columns) <- con.columns
    p <- plot_constraint_histogram(out.df, out.con.columns, con.identifier, boundaries)
    return(p)
})
#' Plot for Comparing Primer Coverage Constraints.
#'
#' @param primers List with objects of class \code{Primers}. 
#' @param settings A \code{DesignSettings} object.
#' @param active.constraints Names of the coverage constraints to be plotted.
#' @param highlight.set Primer sets to highlight in the plot.
#' @return Plot of primer coverage constraints for multiple sets.
#' @keywords internal
setMethod("plot_cvg_constraints", 
    signature(primers = "list"),
    function(primers, settings, active.constraints, highlight.set = NULL) {
        require_packages("ggplot2", "plotting")

    cvg.constraints <- cvg_constraints(settings)
    # select only the active constraints
    con.columns <- names(cvg.constraints)[names(cvg.constraints) %in% active.constraints]
    if (length(con.columns) == 0) {
        warning("No coverage constraint data available for plotting.")
        return(NULL)
    }
    con.identifier <- constraints_to_unit(con.columns, use.unit = FALSE)
    boundaries <- cvg.constraints[con.columns]
    new.data <- primers
    # transform string columns to numeric by replication:
    for (i in seq_along(primers)) {
        primer.df <- primers[[i]]
        sel.cols <- con.columns[con.columns %in% colnames(primer.df)]
        missing.cols <- con.columns[!con.columns %in% colnames(primer.df)]
        df <- do.call(rbind, lapply(seq_len(nrow(primer.df)), function(x) asS3(primer.df[rep(x, primer.df$primer_coverage[x]), ])))
        if (length(df) != 0 && nrow(df) != 0) {
            # constraint is present in data set
            for (j in (seq_along(sel.cols))) {
                col <- sel.cols[j]
                val <- as.numeric(unlist(strsplit(as.character(primer.df[, col]), split = ",")))
                df[, col] <- val
            }
        } else {
            # constraint is not present
            df <- data.frame()
        }
        for (col in missing.cols) {
            df[[col]] <- rep(NA, nrow(df))
        }
        new.data[[i]] <- df
    }
    out.con.columns <- as.list(con.columns)
    names(out.con.columns) <- con.columns
    p <- plot_primer_comparison_box(new.data, con.identifier, out.con.columns, 
        boundaries, show.points = FALSE, highlight.set = highlight.set)
    return(p)
})

#' @rdname Plots
#' @name Plots
#' @aliases plot_constraint_deviation
#' @details
#' The deviations for \code{plot_constraint_deviation} are computed in the following way. Let the
#' minimum and maximum allowed constraint values be given by
#' the interval \eqn{[s, e]} and the observed value be \eqn{p}. Then,
#' if \eqn{p < s}, we output \eqn{-p/|s|}, if \eqn{p > e} we output \eqn{p/|e|},
#' and otherwise, i.e. if \eqn{s <= p <= e}, we output 0.
#'
#' @return \code{plot_constraint_deviation} returns a plot showing the deviations of the primer properties from the target constraints.
#' @export
#' @include primers.R settings.R
setGeneric("plot_constraint_deviation", 
    function(primers, settings, active.constraints = names(constraints(settings)), ...) {
        deprecate_v2("'plot_constraint_deviation'", paste("Use",
            "plot_constraint_fulfillment(), which shows how far a primer is",
            "past a limit, and plot_constraint() for the values."))
        if (is(settings, "DesignSettings")) {
            # use only the constraints that are defined in the settings
            active.constraints <- active.constraints[active.constraints %in% names(constraints(settings))]
        } else {
            # no settings available -> trust that the input is ok for now
        }
        primers <- without_partners(primers)
        standardGeneric("plot_constraint_deviation")
})

#' Plot of Constraint Deviations for a Single Primer Set.
#'
#' Plots a box plot of deviations of 
#' primer properties from the target ranges.
#'
#' @param primers An evaluated object of class \code{Primers}.
#' @param settings A \code{DesignSettings} object
#' containing the target ranges for the primer properties.
#' @param active.constraints Constraint identifiers to be plotted.
#' @return A boxplot of deviations
#' @keywords internal
setMethod("plot_constraint_deviation", 
    signature(primers = "Primers"),
    function(primers, settings, active.constraints) {
        require_packages("ggplot2", "plotting")
        constraint.settings <- constraints(settings)
        constraint.settings <- constraint.settings[names(constraint.settings) %in% active.constraints]
        df <- get_constraint_deviation_data(primers, constraint.settings)
        if (length(df) == 0) {
            return(NULL)
        }
        # modify constraint names 
        constraint.names <- unlist(constraints_to_unit(levels(df$Constraint), TRUE))
        title <- "Constraint deviations"
        abs.total.deviation <- mean(abs(df$Deviation)) * 100
        abs.total.deviation <- paste0("mean |deviation| = ", 
                                round(abs.total.deviation, 0), "%")
        title <- paste0(title, " (", abs.total.deviation, ")")
        # set up colors
        pal <- getOption("openPrimeR.plot_colors")["Constraint"] # the RColorBrewer palette to use
        colors <- colorRampPalette(brewer_colors(8, pal))(length(unique(df$Constraint)))
        p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[["Constraint"]], y = .data[["Deviation"]], colour = .data[["Constraint"]])) + 
            ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1)) +
            ggplot2::ggtitle(title) +
            ggplot2::ylab("Deviation from target") +
            ggplot2::geom_boxplot(outlier.shape = NA) +
            ggplot2::geom_point(alpha = 0.4, position = ggplot2::position_jitter(width = 0.25, 
                height = 0)) + 
            ggplot2::scale_y_continuous(labels = percent_labels) +
            ggplot2::scale_x_discrete(labels = constraint.names) +
            ggplot2::guides(colour = "none") + 
            ggplot2::scale_colour_manual(values = colors)
        return(p)
})
#' Plot of Constraint Deviations for Multiple Primer Sets.
#'
#' Plots a box plot of the absolute mean deviation of each primer 
#' for comparing multiple primer sets.
#'
#' @param settings A \code{DesignSettings} object
#' containing the target ranges for the primer properties.
#' @param active.constraints Constraint identifiers to be plotted.
#' @param deviation.per.primer Whether to show the deviation per primer or per constraint.
#' @return A boxplot of deviations
#' @keywords internal
setMethod("plot_constraint_deviation", 
    signature(primers = "list"),
    function(primers, settings, active.constraints, deviation.per.primer = FALSE) {
        require_packages("ggplot2", "plotting")
        # check class of primer.data entries
        c <- vapply(primers, function(x) class(x)[1], character(1))
        if (!all(c == "Primers")) {
            stop("Please ensure that all 'primers' objects are of class 'Primers'.")
        }
        # select active.constraints
        constraint.settings <- constraints(settings)
        constraint.settings <- constraint.settings[names(constraint.settings) %in% active.constraints]
        if (length(constraint.settings) == 0) {
            warning("No active constraint settings available.")
            return(NULL)
        }
        plot.data <- vector("list", length(primers))
        for (i in seq_along(primers)) {
            primer.df <- primers[[i]]
            df <- get_constraint_deviation_data(primer.df, constraint.settings)
            plot.data[[i]] <- df
        }
        plot.data <- do.call(rbind, plot.data)
        if (length(plot.data) == 0) {
            warning("No constraint data available for plotting.") 
            return(NULL)
        }
        # transform to mean absolute deviation 
        ylab <- "Absolute deviation"
        if (deviation.per.primer) {
            # show deviation per primer across all constraints
            plot.data <- ddply(plot.data, c("ID", "Run"), summarize, Mean_Deviation = mean(abs(substitute(Deviation))))
            col.id <- "Run"
            title <- "Deviations per primer and set"
        } else {
            # show deviation per considered constraint across all primers
            plot.data <- ddply(plot.data, c("Constraint", "Run"), summarize, Mean_Deviation = abs(substitute(Deviation)))
            col.id <- "Constraint"
            title <- "Deviations per constraint and set"
        }
        # set up colors
        pal <- getOption("openPrimeR.plot_colors")[col.id] # the RColorBrewer palette to use
        colors <- colorRampPalette(brewer_colors(8, pal))(length(unique(plot.data[[col.id]])))
        p <- ggplot2::ggplot(plot.data, ggplot2::aes(x = .data[["Run"]], y = .data[["Mean_Deviation"]], colour = .data[[col.id]])) + 
            ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1)) +
            ggplot2::ggtitle(title) +
            ggplot2::ylab(ylab) + 
            # don't show individual points too large...
            ggplot2::geom_boxplot(outlier.size = 0.75) + 
            ggplot2::scale_y_continuous(labels = percent_labels)

        if (deviation.per.primer) {
            # show deviation per primer -> don't show legend for each primer
            p <- p +
                ggplot2::guides(colour = "none") 
        } else {
            constraint.names <- constraints_to_unit(levels(plot.data$Constraint), FALSE)
            # change names of constraints
            p <- p + 
                ggplot2::scale_colour_manual(labels = constraint.names, values = colors)
        }
        return(p)
})


