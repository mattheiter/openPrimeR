# Helpers for data frames in base R.
#
# They replace the packages plyr and reshape2 for the few operations that the
# package needs and keep the names and results of the functions they replace.

#' Split, Apply, Combine for Data Frames.
#'
#' The groups are ordered by the values of the grouping variables, the first
#' variable varying slowest. A function that is \code{summarize} gets its
#' arguments evaluated within each group.
#'
#' @param .data A data frame.
#' @param .variables Names of the grouping columns, or \code{.()} for none.
#' @param .fun A function that gets the rows of a group (with
#' \code{summarize}, its expressions are evaluated in the rows of the group).
#' @param ... Further arguments for \code{.fun}.
#' @return A data frame with the grouping columns and the results.
#' @keywords internal
ddply <- function(.data, .variables, .fun = NULL, ...) {
    dots <- as.list(substitute(list(...)))[-1]
    caller <- parent.frame()
    if (methods::is(.data, "data.frame") && isS4(.data)) {
        .data <- methods::S3Part(.data, strictS3 = TRUE)
    }
    .data <- as.data.frame(.data, stringsAsFactors = FALSE)
    variables <- as.character(.variables)
    if (nrow(.data) == 0) {
        return(data.frame())
    }
    if (length(variables) == 0) {
        group <- rep(1L, nrow(.data))
    } else {
        codes <- lapply(.data[variables], function(x) {
            as.integer(factor(x, exclude = NULL))
        })
        group <- do.call(order, unname(codes))
        key <- do.call(paste, c(unname(codes), sep = "\r"))
        group <- match(key, unique(key[group]))
    }
    pieces <- split(seq_len(nrow(.data)), group)
    results <- lapply(pieces, function(rows) {
        piece <- .data[rows, , drop = FALSE]
        attr(piece, "group_variables") <- variables
        if (identical(.fun, summarize)) {
            result <- summarize_expressions(piece, dots, caller)
        } else {
            result <- .fun(piece, ...)
        }
        result <- as.data.frame(result, stringsAsFactors = FALSE)
        labels <- piece[1, variables, drop = FALSE]
        if (length(variables) == 0) {
            labels <- data.frame(.all = 1L)
        }
        labels <- labels[rep(1L, max(nrow(result), 1L)), , drop = FALSE]
        rownames(labels) <- NULL
        result <- result[, setdiff(names(result), names(labels)), drop = FALSE]
        cbind(labels, result)
    })
    out <- rbind.fill(results)
    rownames(out) <- NULL
    out
}

# the expressions of a summarize call, evaluated in the data of a group
summarize_expressions <- function(data, expressions, caller) {
    names.given <- names(expressions)
    if (is.null(names.given)) {
        names.given <- rep("", length(expressions))
    }
    unnamed <- names.given == ""
    names.given[unnamed] <- vapply(expressions[unnamed],
        function(e) paste(deparse(e), collapse = ""), character(1))
    # like plyr, later expressions see the results of earlier ones
    scope <- as.list(data)
    values <- list()
    for (i in seq_along(expressions)) {
        value <- eval(expressions[[i]], scope, caller)
        values[[i]] <- value
        scope[[names.given[i]]] <- value
    }
    names(values) <- names.given
    as.data.frame(values, stringsAsFactors = FALSE, check.names = FALSE)
}

#' Summaries of Groups.
#'
#' Only for use as the function of \code{ddply}, which evaluates the
#' expressions in each group.
#'
#' @param .data A data frame.
#' @param ... Named expressions.
#' @return A data frame with a column for every expression.
#' @keywords internal
summarize <- function(.data, ...) {
    summarize_expressions(.data, as.list(substitute(list(...)))[-1],
        parent.frame())
}

#' Evaluation in the Caller (Compatibility).
#'
#' \code{ddply} evaluates the expressions of \code{summarize} in the groups
#' anyway, so this returns the function.
#'
#' @param f A function.
#' @return \code{f}.
#' @keywords internal
here <- function(f) f

#' Grouping Variables (Compatibility).
#'
#' @param ... Names of variables.
#' @return The names as characters.
#' @keywords internal
. <- function(...) {
    vapply(as.list(substitute(list(...)))[-1], function(x) {
        paste(deparse(x), collapse = "")
    }, character(1))
}

#' Order the Rows of a Data Frame.
#'
#' @param .data A data frame.
#' @param ... Expressions evaluated in \code{.data}, in order of priority.
#' @return The data frame with its rows ordered.
#' @keywords internal
arrange <- function(.data, ...) {
    keys <- eval(substitute(list(...)), as.list(.data), parent.frame())
    .data[do.call(order, keys), , drop = FALSE]
}

# a function that applies f to the columns of a data frame that fit
column_wise <- function(fit, .fun, ...) {
    function(df) {
        df <- as.data.frame(df)
        df <- df[, setdiff(names(df), attr(df, "group_variables")),
            drop = FALSE]
        columns <- vapply(df, fit, logical(1))
        as.data.frame(lapply(df[columns], .fun, ...), stringsAsFactors = FALSE)
    }
}

#' Apply a Function to the Discrete Columns.
#'
#' For use in \code{ddply}: the grouping columns are left out.
#'
#' @param .fun A function.
#' @param ... Further arguments for \code{.fun}.
#' @return A function of a data frame.
#' @keywords internal
catcolwise <- function(.fun, ...) {
    column_wise(function(x) is.factor(x) || is.character(x) || is.logical(x),
        .fun, ...)
}

#' Apply a Function to the Numeric Columns.
#'
#' For use in \code{ddply}: the grouping columns are left out.
#'
#' @param .fun A function.
#' @param ... Further arguments for \code{.fun}.
#' @return A function of a data frame.
#' @keywords internal
numcolwise <- function(.fun, ...) {
    column_wise(is.numeric, .fun, ...)
}

#' Row Binding with Missing Columns Filled.
#'
#' @param ... Data frames, or one list of them. \code{NULL} is skipped.
#' @return A data frame with the columns of all, \code{NA} where missing.
#' @keywords internal
rbind.fill <- function(...) {
    frames <- list(...)
    single <- length(frames) == 1 && is.list(frames[[1]])
    if (single && !is.data.frame(frames[[1]])) {
        frames <- frames[[1]]
    }
    frames <- lapply(frames[!vapply(frames, is.null, logical(1))],
        function(x) {
            if (isS4(x)) methods::S3Part(x, strictS3 = TRUE) else x
        })
    frames <- frames[vapply(frames, function(x) ncol(x) > 0, logical(1))]
    if (length(frames) == 0) {
        return(data.frame())
    }
    columns <- unique(unlist(lapply(frames, names)))
    filled <- lapply(frames, function(x) {
        for (column in setdiff(columns, names(x))) {
            x[[column]] <- rep(NA, nrow(x))
        }
        x[, columns, drop = FALSE]
    })
    out <- do.call(rbind, filled)
    rownames(out) <- NULL
    out
}

#' Long Format of a Data Frame or Matrix.
#'
#' @param data A data frame or a matrix.
#' @param id.vars Columns to repeat.
#' @param measure.vars Columns to stack; by default all others.
#' @param variable.name Name of the column with the names of the stacked
#' columns.
#' @param value.name Name of the column with the values.
#' @return A data frame in long format. A matrix gives the columns \code{Var1}
#' and \code{Var2} for its rows and columns instead.
#' @keywords internal
melt <- function(data, id.vars, measure.vars,
    variable.name = "variable", value.name = "value", id = NULL) {
    if (!is.data.frame(data)) {
        data <- as.matrix(data)
        rows <- seq_len(nrow(data))
        if (!is.null(rownames(data))) {
            rows <- factor(rownames(data), levels = unique(rownames(data)))
        }
        columns <- seq_len(ncol(data))
        if (!is.null(colnames(data))) {
            columns <- utils::type.convert(colnames(data), as.is = FALSE)
        }
        out <- data.frame(Var1 = rep(rows, ncol(data)),
            Var2 = rep(columns, each = nrow(data)), as.vector(data))
        names(out)[3] <- value.name
        return(out)
    }
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    if (missing(id.vars) && !is.null(id)) {
        id.vars <- id
    }
    if (missing(id.vars) && missing(measure.vars)) {
        discrete <- vapply(data, function(x) {
            is.factor(x) || is.character(x) || is.logical(x)
        }, logical(1))
        id.vars <- names(data)[discrete]
        measure.vars <- names(data)[!discrete]
    } else if (missing(measure.vars)) {
        measure.vars <- setdiff(names(data), id.vars)
    } else if (missing(id.vars)) {
        id.vars <- setdiff(names(data), measure.vars)
    }
    if (is.numeric(id.vars)) {
        id.vars <- names(data)[id.vars]
    }
    if (is.numeric(measure.vars)) {
        measure.vars <- names(data)[measure.vars]
    }
    n <- nrow(data)
    ids <- data[rep(seq_len(n), length(measure.vars)), id.vars, drop = FALSE]
    values <- unlist(lapply(data[measure.vars], function(x) {
        if (is.factor(x)) as.character(x) else x
    }), use.names = FALSE)
    variable <- factor(rep(measure.vars, each = n), levels = measure.vars)
    out <- cbind(ids, variable, values)
    names(out) <- c(id.vars, variable.name, value.name)
    rownames(out) <- NULL
    out
}

#' Wide Format of a Long Data Frame.
#'
#' @param data A data frame in long format, as made by \code{melt}.
#' @param formula \code{ids ~ variable}, with the id columns joined by
#' \code{+}.
#' @param value.var The column with the values.
#' @return A data frame with a column for every level of the variable, one row
#' per combination of the ids in sorted order.
#' @keywords internal
dcast <- function(data, formula, value.var = "value") {
    sides <- strsplit(paste(deparse(formula), collapse = ""), "~")[[1]]
    ids <- trimws(strsplit(sides[1], "+", fixed = TRUE)[[1]])
    variable <- trimws(sides[2])
    id.rows <- unique(data[ids])
    id.rows <- id.rows[do.call(order, unname(as.list(id.rows))), ,
        drop = FALSE]
    key <- function(x) do.call(paste, c(unname(as.list(x[ids])), sep = "\r"))
    levels.wide <- if (is.factor(data[[variable]])) {
        levels(droplevels(data[[variable]]))
    } else {
        sort(unique(data[[variable]]))
    }
    out <- id.rows
    row.key <- key(id.rows)
    for (level in levels.wide) {
        part <- data[data[[variable]] == level, , drop = FALSE]
        index <- match(row.key, key(part))
        out[[as.character(level)]] <- part[[value.var]][index]
    }
    rownames(out) <- NULL
    out
}
