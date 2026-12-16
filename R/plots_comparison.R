#' @rdname AnalysisStats
#' @name AnalysisStats
#' @return \code{get_comparison_table} returns a data frame summarizing
#' the properties of the provided primer data sets.
#' @export
#' @examples
#' 
#' # Summarize the properties of multiple primer sets
#' data(Comparison)
#' primer.data <- Comparison$primers
#' template.data <- Comparison$templates
#' settings <- Comparison$settings
#' template.data <- template.data[1:5]
#' primer.data <- Map(check_constraints, primer.data[1:5], template.data,
#'                    MoreArgs = list(settings = settings))
#' tab <- get_comparison_table(template.data[1:3], primer.data[1:3], "IGH")
get_comparison_table <- function(templates, primers, sample.name = NULL) {
    # both orders work: the classes tell templates and primers apart
    first.is.primers <- is(templates, "Primers") || (is.list(templates) &&
        !is(templates, "data.frame") && length(templates) != 0 &&
        is(templates[[1]], "Primers"))
    if (first.is.primers && (is(primers, "Templates") || (is.list(primers) &&
        !is(primers, "data.frame") && length(primers) != 0 &&
        is(primers[[1]], "Templates")))) {
        swapped <- templates
        templates <- primers
        primers <- swapped
    }
    shared <- share_templates(primers, templates, label.templates = FALSE)
    primers <- without_partners(shared$primers)
    templates <- shared$templates
    if (is(templates, "Templates") && is(primers, "Primers")) {
        templates <- list(templates)
        primers <- list(primers)
    } 
    if (!is(templates, "list") || !is(primers, "list")) {
        stop("Pass a 'Templates' and a 'Primers' object, or a list of each, ",
            "in this order: get_comparison_table(templates, primers).",
            call. = FALSE)
    }
    if (length(templates) != 0) {
        if (length(sample.name) == 0) {
            sample.name <- sapply(templates, function(x) unique(x$Run))
        } else if (length(sample.name) == 1) {
            sample.name <- rep(sample.name, length(templates))
        } else if (length(sample.name) != length(templates)) {
            stop("Incorrect number of sample names provided.")
        }
        if (length(templates) != length(primers)) {
            stop("Please ensure that you provide the same number of templates as primers.")
        }
    }
    template.classes <- vapply(templates, function(x) class(x)[1], character(1))
    if (any(template.classes != "Templates")) {
        stop("Input templates should be a list with objects ",
             "of class 'Templates'.")

    }
    primer.classes <- vapply(primers, function(x) class(x)[1], character(1))
    if (any(primer.classes != "Primers")) {
        stop("Input primers should be a list with objects ",
             "of class 'Primers'.")
    }
    all.results <- vector("list", length(primers))
    for (j in seq_along(primers)) {
        primer.df <- primers[[j]]
        lex.seq <- templates[[j]]
        set.name <- unique(primer.df$Run)
        mode.directionality <- get_analysis_mode(primer.df)
        set.stats <- primer_set_parameter_stats(primer.df, mode.directionality, lex.seq)
        if (length(set.stats) != 0) {
            cur.result <- data.frame(Primers = set.name, Templates = sample.name[j], stringsAsFactors = FALSE)
            set.stats <- cbind(cur.result, set.stats, row.names = NULL, stringsAsFactors = FALSE)
        }
        all.results[[j]] <- set.stats
    }
    sample.result <- do.call(rbind.fill, all.results)
    if (length(sample.result) != 0) {
        # nice labels for columns without underscores:
        colnames(sample.result) <- gsub("_", " ", colnames(sample.result))
    }
    return(sample.result)
}
#' Preparation of Comparison Plot for Evaluation.
#'
#' @param primer.data List with objects of class \code{Primers}. Each 
#' list entry corresponds to a single primer set.
#' @param constraint.settings List with settings for each constraint.
#' If \code{NULL} (the default), use the available evaluation results
#' in \code{primer.data}.
#' @param plot.p.vals Whether p-values from Fisher's exact test
#' should be annotated for every primer set.
#' @param all.row Whether to add the share of primers that fulfill all
#' constraints (the constraint \code{all}).
#' @param drop Constraints to leave out.
#' @return Plot indicating the ratio of primers
#' fulfilling the constraints specified in \code{constraint.settings}
#' for each primer set in \code{primer.data}. 
#' @keywords internal
prepare_constraint_plot <- function(primer.data, 
        constraint.settings, plot.p.vals = FALSE, all.row = FALSE,
        drop = NULL) {
    if (length(primer.data) == 0) {
        return(NULL)
    }
    if (length(constraint.settings) == 0) {
        return(NULL)
    }
    # check type of primers
    primer.classes <- vapply(primer.data, function(x) class(x)[1], character(1))
    if (any(primer.classes != "Primers")) {
        stop("Input primers should be lists with objects ",
             "of class 'Primers' ...")
    }
    # determine available columns of the primer sets
    primer.data <- lapply(primer.data, with_eval_flags)
    eval.cols <- get_eval_cols(primer.data, constraint.settings)
    eval.cols <- setdiff(eval.cols, paste0("EVAL_", drop))
    if (length(eval.cols) == 0) {
        # nothing to plot
        return(NULL)
    }
    if (length(constraint.settings) != 0) {
        # re-evaluate primer.data with the available input constraints
        eval.names <- gsub("^EVAL_", "", eval.cols)
        primer.data <- eval_comparison_primers(primer.data, constraint.settings[names(constraint.settings) %in% eval.names])
    } 
    # determine frequency of fulfilled constraints
    new.df <- NULL
    p.vals <- rep(NA, length(primer.data))
    for (i in seq_along(primer.data)) {
        primer.df <- asS3(primer.data[[i]])
        if (nrow(primer.df) != 0) {
            if (plot.p.vals) {
                # compute p-vals
                p.data <- without_deprecation(
                    primer_significance(primer.df, active.constraints = names(constraint.settings)))
                if (length(p.data) != 0) {
                    p.val <- as.numeric(p.data)
                } else {
                    p.val <- NA
                }
                p.vals[i] <- p.val
            } else {
                p.val <- NA
            }
            eval.df <- primer.df[, eval.cols[eval.cols %in% colnames(primer.df)],
                drop = FALSE]
            if (nrow(eval.df) != 0) {
                df <- data.frame(t(apply(eval.df, 2, function(x) length(which(x))/nrow(eval.df))))
                df <- cbind(Run = unique(primer.df$Run), P_value = p.val, df)
                if (all.row) {
                    # the primers that fulfill every constraint
                    every <- apply(eval.df, 1, function(x) all(x %in% TRUE))
                    df$EVAL_all <- mean(every)
                }
                m.df <- melt(df, c("Run", "P_value"), variable.name = "Constraint", value.name = "Ratio")
            } else {
                m.df <- NULL
            }
            new.df <- rbind(new.df, m.df)
        }
    }
    if (length(new.df) != 0 && length(p.vals) != 0) {
        # adjust/assign p-vals for multiple hypothesis testing
        m <- match(new.df$P_value, p.vals) 
        p.vals <- p.adjust(p.vals, method = "bonf")
        new.df$P_value <- p.vals[m]
    }
    # re-name constraints
    if (length(new.df) != 0) {
        new.df$Constraint <- gsub("EVAL_", "", new.df$Constraint)
        levels <- unique(new.df$Constraint)[order(as.character(unique(new.df$Constraint)))]
        new.df$Constraint <- factor(new.df$Constraint, levels = levels)
        # order Runs by name
        new.df$Run <- factor(new.df$Run, levels = unique(new.df$Run)[order(as.character(unique(new.df$Run)))])
        if (plot.p.vals) {
            p.rep <- format(new.df$P_value, scientific = TRUE, digits = 2)
            new.df$Run <- paste(new.df$Run, " (p-val: ", p.rep, ")", sep = "")
        }
    }
    return(new.df)
}
#' Boxplot for Primer Comparison
#'
#' Constructs a box plot showing constraint values for each primer set.
#'
#' @param primer.data List with primer data frames.
#' @param con.identifier Identifier of constraint to be plotted.
#' @param con.cols Column names with the constraint values in the primer data frames.
#' @param boundaries List with constraint settings.
#' @param y.limits Limits for the extent of the y-axis.
#' @param show.points If \code{TRUE} (the default), individual data points
#' are visualized in the boxplot, otherwise they are not shown.
#' @param highlight.set The identifier of a primer set to highlight in the plot.
#' @param nfacets A numeric providing the number of facet columns to show.
#' By default \code{nfacets} is \code{NULL} such that the number of 
#' facet columns is chosen automatically.
#' @return A boxplot for primer comparison.
#' @keywords internal
plot_primer_comparison_box <- function(primer.data,
    con.identifier, con.cols, boundaries, y.limits = NULL, 
    show.points = TRUE, highlight.set = NULL, nfacets = NULL) {

    if (length(primer.data) == 0) {
        return(NULL)
    }
    if (length(con.cols) == 0) {
        # no constraints to be plotted according to 'con.cols'
        return(NULL)
    }
    #print("plot_primer.box: nbr facet cols is:")
    #print(nfacets)
    plot.df <- rbind.primer.data(primer.data)
    if (length(plot.df) == 0) {
        return(NULL)
    }
    if (any(unlist(lapply(con.cols, function(x) !x %in% colnames(plot.df))))) {
        return(NULL)
    }
    long <- constraint_long(plot.df, con.cols)
    if (length(highlight.set) != 0) {
        # check whether highlight set is specified correctly
        m <- match(highlight.set, long$Run)
        na.idx <- which(is.na(m))
        if (length(na.idx) != 0) {
            msg <- paste("Highlight set not available in data:",
                paste(highlight.set[na.idx], collapse = ","))
            warning(msg)
            highlight.set <- highlight.set[!is.na(m)]
        }
    }
    p <- constraint_value_plot(long, boundaries, highlight.set = highlight.set,
        ncol = nfacets, show.points = show.points, xlim = y.limits)
    return(p)
}
