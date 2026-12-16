################
# Input/Output
################

#' Writes a FASTA File.
#'
#' @param seqs Character vector of sequences.
#' @param labels Character vector of labels, without the leading \code{>}.
#' @param fname Path of the file.
#' @param width Line width of the sequences.
#' @return Nothing; writes the file.
#' @keywords internal
write_fasta <- function(seqs, labels, fname, width = 60L) {
    lines <- unlist(lapply(seq_along(seqs), function(i) {
        n <- nchar(seqs[i])
        starts <- seq(1L, max(n, 1L), by = width)
        c(paste0(">", labels[i]),
            substring(seqs[i], starts, pmin(starts + width - 1L, n)))
    }))
    writeLines(as.character(lines), fname)
}

#' Check for Report Dependencies.
#'
#' Checks whether the programs and packages that the HTML report needs are
#' there: Pandoc, and the R packages rmarkdown and knitr.
#'
#' @return A logical vector giving the dependency availability status.
#' @keywords internal
check_report_deps <- function() {
    pandoc.available <- Sys.which("pandoc") != "" ||
        (requireNamespace("rmarkdown", quietly = TRUE) &&
            rmarkdown::pandoc_available())
    out <- c(Pandoc = unname(pandoc.available),
        rmarkdown = requireNamespace("rmarkdown", quietly = TRUE),
        knitr = requireNamespace("knitr", quietly = TRUE))
    return(out)
}

#' The File Name of a Report.
#'
#' The report is an HTML file. A name that ends in \code{.pdf} (the file type of
#' version 1) gets the ending \code{.html} and a message; a name without an
#' ending of HTML gets \code{.html} added.
#'
#' @param fname The file name given by the user.
#' @return The name of the HTML file.
#' @keywords internal
report_file_name <- function(fname) {
    if (grepl("\\.pdf$", fname, ignore.case = TRUE)) {
        fixed <- sub("\\.pdf$", ".html", fname, ignore.case = TRUE)
        say("The report is an HTML file now (print it to PDF from the ",
            "browser if you need a PDF): writing ", fixed, ".")
        return(fixed)
    }
    if (!grepl("\\.html?$", fname, ignore.case = TRUE)) {
        fixed <- paste0(fname, ".html")
        say("Writing the HTML report to ", fixed, ".")
        return(fixed)
    }
    fname
}

#' Renders an rmarkdown file using Pandoc.
#'
#' Creates a self-contained HTML report using rmarkdown and Pandoc by passing
#' the specified \code{params} to the markdown file given by
#' \code{report_template} and storing the HTML in \code{out.file}.
#'
#' @param params A list with parameters for the R markdown parser.
#' @param report_template A character vector giving the basename of the
#' Rmarkdown template to use for report creation.
#' @param out.file The filename of the report to be created.
#' @return The path of the report, invisibly; \code{NULL} with a warning if
#' it could not be created.
#' @keywords internal
render_report <- function(params, report_template, out.file) {
    deps <- check_report_deps()
    missing.deps <- names(deps)[which(!deps)]
    if (length(missing.deps) != 0) {
        warning("Cannot create the report: missing ",
            paste(missing.deps, collapse = ", "), ". Pandoc is installed ",
            "from https://pandoc.org, rmarkdown and knitr from CRAN.",
            call. = FALSE)
        return(invisible(NULL))
    }
    out.file <- report_file_name(out.file)
    report.template.dir <- system.file("extdata", "report",
        package = "openPrimeR")
    # build in a folder of its own: the templates are copied next to the
    # report, and the folder may not be writable or may hold other files
    generation.dir <- tempfile("openPrimeR_report")
    dir.create(generation.dir)
    on.exit(unlink(generation.dir, recursive = TRUE), add = TRUE)
    dir_copy(report.template.dir, generation.dir, overwrite = TRUE)
    template <- file.path(generation.dir, report_template)
    if (!dir.exists(dirname(out.file))) {
        dir.create(dirname(out.file), showWarnings = FALSE, recursive = TRUE)
    }
    out.file <- file.path(normalizePath(dirname(out.file)), basename(out.file))
    built <- file.path(generation.dir, basename(out.file))
    problem <- tryCatch({
        rmarkdown::render(template, output_file = built,
            params = params, envir = new.env(parent = globalenv()),
            quiet = TRUE)
        NULL
    }, error = function(e) conditionMessage(e))
    if (!is.null(problem) || !file.exists(built)) {
        warning("The report could not be created (step: rendering ",
            report_template, "). Reason: ",
            if (is.null(problem)) "no file was produced" else problem,
            call. = FALSE)
        return(invisible(NULL))
    }
    if (!isTRUE(file.copy(built, out.file, overwrite = TRUE))) {
        warning("The report was created, but could not be written to '",
            out.file, "'.", call. = FALSE)
        return(invisible(NULL))
    }
    invisible(out.file)
}

#' Read FASTA File.
#'
#' Reads the input FASTA file.
#'
#' @param fasta.file The path to a FASTA file.
#' @param NTs The allowed set of nucleotides.
#' @return List with vectors of chars.
#' @keywords internal
my_read_fasta <- function(fasta.file, NTs) {
    # NTs: supported NTs
    if (!file.exists(fasta.file)) {
        stop("The input fasta.file did not exist at: '", fasta.file, "'")
    }
    lines <- sub("\r$", "", readLines(fasta.file, warn = FALSE))
    headers <- which(startsWith(lines, ">"))
    if (length(headers) == 0) {
        stop("no line starting with a > character found")
    }
    ends <- c(headers[-1] - 1L, length(lines))
    seqs <- lapply(seq_along(headers), function(i) {
        body <- lines[seq_len(ends[i] - headers[i]) + headers[i]]
        chars <- strsplit(tolower(paste(body, collapse = "")), "")[[1]]
        structure(chars[chars != " "],
            name = sub("^>[ \t]*([^ \t]*).*", "\\1", lines[headers[i]]),
            Annot = lines[headers[i]])
    })
    names(seqs) <- vapply(seqs, attr, character(1), "name")
    empty <- which(lengths(seqs) == 0)
    if (length(empty) != 0) {
        my_error("FastaEmptySequence", paste0("The sequences with the ",
            "following headers are empty: ",
            paste(names(seqs)[empty], collapse = ", ")))
    }
    # check whether the seqs are in the NT alphabet
    sanity.check <- unlist(lapply(seqs, function(x) all(x %in% NTs)))
    idx <- which(!sanity.check)
    # message(idx)
    if (length(idx) != 0) {
        msg <- "Some sequences contained non-supported characters. Supported are the following characters: "
        sup <- paste(NTs, collapse = ", ")
        loc <- paste(sapply(idx, function(x) attr(seqs[[x]], "name")), collapse = ", ")
        pre <- "The sequences with the following headers contained non-supported characters: "
        msg <- paste(msg, sup, ". ", pre, loc, sep = "")
        my_error("FastaAlphabetError", msg)
    }
    return(seqs)
}
add_cvg_to_workbook <- function(cvg.matrix, wb, start.row, start.col, is.first.entry = FALSE) {
    # wb workbook
    # start.col The column to start writing into (counting from 1)
    # position for row/column style separators:
    # c <- seq(start.col, ncol(cvg.matrix) - 1)
    # r <- seq(start.row, start.row + nrow(cvg.matrix) - 1)
    if (is.first.entry) {
        #r <- r + 1
        openxlsx::writeData(wb, 1, cvg.matrix, 
              startCol = start.col, startRow = start.row,
              rowNames = FALSE, colNames = TRUE, borders = "all",
              borderColour = "#000000")

    } else {
        openxlsx::writeData(wb, 1, cvg.matrix, 
              startCol = start.col, startRow = start.row,
              rowNames = FALSE, colNames = FALSE, borders = "all",
              borderColour = "#000000")

    }
    # styles:
    #bodyStyle <- createStyle(border="Bottom", 
                            #borderColour = "#000000",
                            #borderStyle = "thick")
    #r <- tail(r,1)
    # doesnt work:
    #addStyle(wb, sheet = 1, bodyStyle, rows = r, cols = c, gridExpand = TRUE)
    #setColWidths(wb, 1, cols=1, widths = 21) ## set column width for row names column
    return(wb)
}

# The positions, among the covered templates of each primer, of the events with
# at most `allowed` mismatches. The forward primers use the mismatches of the
# forward events, the reverse primers those of the reverse events, and a row
# with both takes the templates that count in both directions.
allowed_mismatch_index <- function(primer.df, allowed) {
    split_mismatches <- function(column) {
        lapply(strsplit(primer.df[[column]], split = ","), as.numeric)
    }
    fw.idx <- lapply(split_mismatches("Nbr_of_mismatches_fw"),
        function(x) which(x <= allowed))
    rev.idx <- lapply(split_mismatches("Nbr_of_mismatches_rev"),
        function(x) which(x <= allowed))
    lapply(seq_len(nrow(primer.df)), function(x) {
        if (primer.df$Direction[x] == "fw") {
            fw.idx[[x]]
        } else if (primer.df$Direction[x] == "rev") {
            rev.idx[[x]]
        } else {
            intersect(fw.idx[[x]], rev.idx[[x]])
        }
    })
}

# Whether the coverage columns of the v1 evaluation are there.
has_v1_coverage <- function(primer.df) {
    all(c("Covered_Seqs", "Nbr_of_mismatches_fw", "Nbr_of_mismatches_rev") %in%
        colnames(primer.df))
}

# The most mismatches of a binding site of the primers.
max_site_mismatches <- function(primer.df) {
    if (has_v1_coverage(primer.df)) {
        values <- unlist(strsplit(c(primer.df$Nbr_of_mismatches_fw,
            primer.df$Nbr_of_mismatches_rev), split = ","))
        values <- suppressWarnings(as.numeric(values))
        if (all(is.na(values))) {
            return(0)
        }
        return(max(values, na.rm = TRUE))
    }
    events <- evaluation_covered_events(evaluation_at(primer.df, Inf))
    binds <- events$mismatches[events$status == "binds"]
    if (length(binds) == 0) 0 else max(binds)
}

# The coverage of the primers at most `allowed` mismatches as a matrix with a
# row per primer and a column per template: 1 and 0 for covered and not
# covered, or with `constraint` the lowest annealing free energy of the sites
# on a covered template (NA if not covered). The columns of the v1 evaluation
# are the source if they are there, else the evaluation of the primers.
coverage_matrix_at <- function(primer.df, template.df, allowed,
                               constraint = NULL) {
    if (!has_v1_coverage(primer.df)) {
        ev <- evaluation_at(primer.df, allowed)
        cover <- evaluation_cover(ev, primer.df, template.df)
        cover <- matrix(as.logical(cover), nrow(cover), ncol(cover),
            dimnames = dimnames(cover))
        if (length(constraint) == 0) {
            return(cover * 1)
        }
        binds <- ev$events[ev$events$status == "binds", , drop = FALSE]
        values <- matrix(NA_real_, nrow(primer.df), nrow(template.df),
            dimnames = dimnames(cover))
        lowest <- tapply(binds$free_energy,
            list(factor(binds$primer, primer.df$ID),
                factor(binds$template, template.df$ID)), min)
        values[cover] <- round(lowest[cover], 3)
        return(values)
    }
    allowed.idx <- allowed_mismatch_index(primer.df, allowed)
    cur.df <- primer.df
    cvd.idx <- covered_indices(primer.df, template.df)
    cur.df$Covered_Seqs <- vapply(seq_along(allowed.idx), function(x) {
        paste(template.df$Identifier[cvd.idx[[x]][allowed.idx[[x]]]],
            collapse = ",")
    }, character(1))
    cur.t.df <- update_template_cvg(template.df, cur.df)
    if (length(constraint) == 0) {
        return(t(get_coverage_matrix(cur.df, cur.t.df)))
    }
    split.vals <- strsplit(primer.df[, constraint], split = ",")
    cur.df[, constraint] <- vapply(seq_along(split.vals), function(x) {
        paste(split.vals[[x]][allowed.idx[[x]]], collapse = ",")
    }, character(1))
    t(get_coverage_matrix(cur.df, cur.t.df, constraints = constraint))
}

#' @rdname Output
#' @name Output
#' @aliases create_coverage_xls
#' @return \code{create_coverage_xls} stores information on the
#' primer coverage in a spreadsheet.
#' @export
#' @examples
#'
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- check_constraints(primer.df, template.df, settings)
#' filename <- tempfile("cvg_overview", fileext = ".xls")
#' # Store coverage of a single primer in an XLS file:
#' my.primers <- primer.df[3,]
#' events <- binding_events(my.primers)
#' cvd <- unique(events$template[events$status == "binds"])
#' m <- match(cvd, template.df$ID)
#' my.templates <- template.df[m,]
#' create_coverage_xls(my.primers, my.templates, filename, settings)
create_coverage_xls <- function(primer.df, template.df, fname, settings) {
    if (length(primer.df) == 0 || nrow(primer.df) == 0) {
        return(NULL)
    }
    if (!is(settings, "DesignSettings")) {
        stop("A DesignSettings object is required for settings.")
    }
    if (!is(primer.df, "Primers")) {
        stop("Please input a 'Primers' object.")
    }
    if (!is(template.df, "Templates")) {
        stop("Please input a 'Templates' object.")
    }
    primer.df <- without_partners(primer.df)
    if (!"primer_coverage" %in% colnames(primer.df) &&
        is.null(evaluation_if_possible(primer.df))) {
        stop("The primers are not evaluated. Run check_constraints() first.",
            call. = FALSE)
    }
    cvg.constraints <- cvg_constraints(settings)
    constraints <- names(cvg.constraints)[names(cvg.constraints) %in% "annealing_DeltaG"]
    if (has_v1_coverage(primer.df)) {
        constraints <- constraints[constraints %in% colnames(primer.df)]
    }
    if (length(constraints) > 1) {
        warning("Only one constraint possible at a time. Selecting the first one.")
        constraints <- constraints[1]
    }
    if (!requireNamespace("openxlsx", quietly = TRUE)) {
        stop("Writing a spreadsheet requires the package 'openxlsx'. ",
            "Please install it with install.packages(\"openxlsx\").")
    }
    # initialize workbook:
    wb <- openxlsx::createWorkbook()
    # sheet names have at most 31 characters and no []:*?/\
    sheet <- substr(gsub("\\[|\\]|:|\\*|\\?|/|\\\\", "_", primer.df$Run[1]), 1, 31)
    openxlsx::addWorksheet(wb, sheet)
    # create coverage data for individual mismatch settings:
    mm <- c(0, seq_len(max_site_mismatches(primer.df)))
    # add mismatch column to worksheet:
    mm.column <- data.frame("Allowed_Mismatches" = unlist(lapply(mm, function(x) rep(x, nrow(primer.df)))))
    openxlsx::writeData(wb, 1, mm.column , startCol = 1, 
              rowNames = FALSE)
    #openxlsx::openXL(wb) # error already here: SET_VECTOR_ELT() can only be applied to a list, not a symbol

    start.row <- 1
    for (i in seq_along(mm)) {
        # create coverage data for one mismatch setting
        allowed.mm <- mm[i]
        cvg.matrix <- coverage_matrix_at(primer.df, template.df, allowed.mm,
            constraints)
        cnames <- c("Primer", colnames(cvg.matrix))
        cvg.matrix <- cbind(Primer = rownames(cvg.matrix), 
                                data.frame(cvg.matrix, stringsAsFactors = FALSE))
        cvg.matrix$Primer <- as.character(cvg.matrix$Primer)
        colnames(cvg.matrix) <- cnames
        # add entries to notebook
        wb <- add_cvg_to_workbook(cvg.matrix, wb, start.row = start.row, start.col = 2, is.first.entry = (i == 1))
        if (i == 1) {
            # first entry in workbook
            start.row <- start.row + nrow(primer.df) + 1 # plus the header row
        } else {
            start.row <- start.row + nrow(primer.df)
        }
    }
    # conditional formatting is applied when xls is created and based on the final values ...
    # color according to cvg.matrix entries -> 1 covered, 0 not
    coveredStyle <- openxlsx::createStyle(fontColour = "#000000", bgFill = "#00b050")
    uncoveredStyle <- openxlsx::createStyle(fontColour = "#000000", bgFill = "#ff0000")
    # row and column indices for style rules:
    r <- seq_len(nrow(mm.column)) + 1
    c <- seq_len(nrow(template.df)) + 2 # add 2 for primer and mismatch cols
    if (length(constraints) == 0) {
        match.rule <- "==1"
        mismatch.rule <- "==0"
    } else {
        # annealing
        match.rule <- paste0("<=", cvg.constraints[[constraints]]["max"])
        mismatch.rule <- paste0(">", cvg.constraints[[constraints]]["max"])
    }
    openxlsx::conditionalFormatting(wb, 1, cols = c, rows = r, rule = match.rule, style = coveredStyle)
    openxlsx::conditionalFormatting(wb, 1, cols = c, rows = r, rule = mismatch.rule, style = uncoveredStyle)
    #openxlsx::openXL(wb) # open temporary version for testing!
    openxlsx::saveWorkbook(wb, fname, overwrite = TRUE) 
}

#' Write an HTML Report
#'
#' Creates an HTML report for an evaluated primer set, a design result or a list
#' of evaluated primer sets.
#'
#' @param primers To create a report for a single primer set, please provide
#' an evaluated \code{Primers} object.
#' For creating a report comparing multiple primer sets, please provide
#' a list of \code{Primers} objects.
#' @param templates If \code{primers} is a \code{Primers} object,
#' \code{templates} should be a \code{Templates} object.
#' If \code{primers} is a list of \code{Primers} objects, \code{templates}
#' should be a list of \code{Templates} objects of the same length as
#' \code{primers}, or one \code{Templates} object for all sets. The names of
#' the list label the sets (else their \code{Run}).
#' @param fname The path to the output file.
#' @param settings A \code{DesignSettings} object to be stored to disk.
#' @param sample.name An identifier for your analysis. By default (
#' \code{NULL}), the sample identifier is selected from the
#' \code{Run} column of the input templates.
#' @param used.settings A named list (with fields \code{fw} and \code{rev})
#' containing the settings
#' for designing forward/reverse primers. By default (\code{NULL}),
#' the settings used for the design are not shown in the report.
#' @param ... \code{required.cvg} (optional, default: 1), the desired coverage
#' ratio if \code{primers} is a single primer set.
#' @rdname create_report
#' @name create_report
#' @aliases create_report
#' @return \code{create_report} Creates an HTML file summarizing the results
#' from analyzing one or multiple sets of primers.
#' @export
#' @include primers.R templates.R
#' @note
#' Creating the report requires the external program Pandoc
#' (\url{https://pandoc.org}) and the R packages rmarkdown and knitr. The
#' report is one self-contained HTML file: print it to PDF from the browser if
#' you need a PDF. A file name that ends in \code{.pdf} is changed to
#' \code{.html}.
#' @examples
#' 
#' setting.xml <- example_file("C_Taq_PCR_high_stringency.xml")
#' settings <- read_settings(setting.xml)
#' # The reports need pandoc and take long on a builder.
#' \donttest{
#' # Creation of a report for a single primer set
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- check_constraints(primer.df, template.df, settings)
#' out.file.single <- tempfile("evaluation_report", fileext = ".html")
#' create_report(primer.df, template.df, out.file.single, settings)
#' # Creation of a report for multiple primer sets
#' data(Comparison)
#' primer.data <- Comparison$primers
#' template.data <- Comparison$templates
#' settings <- Comparison$settings
#' set.sizes <- sapply(primer.data, nrow)
#' sel.sets <- order(set.sizes)[1:2]
#' primer.data <- Map(check_constraints, primer.data[sel.sets],
#'                    template.data[sel.sets], MoreArgs = list(settings = settings))
#' template.data <- template.data[sel.sets]
#' out.file.comp <- tempfile("comparison_report", fileext = ".html")
#' create_report(primer.data, template.data, out.file.comp, settings)
#' }
setGeneric("create_report", 
    function(primers, templates, fname, settings = NULL,
             sample.name = NULL, used.settings = NULL, ...) {
        if (inherits(primers, "DesignResult")) {
            # create_report(result, "report.html")
            if (!missing(templates) && is.character(templates) &&
                missing(fname)) {
                fname <- templates
                templates <- NULL
            }
            if (is.null(used.settings)) {
                used.settings <- primers$used_constraints
            }
        }
        given <- unpack_design(primers,
            if (!missing(templates)) templates, settings)
        primers <- given$primers
        templates <- given$templates
        settings <- use_settings(given$settings)
        standardGeneric("create_report")
})
#' Creation of an HTML report.
#' 
#' Creates an HTML report for a set of primers.
#'
#' @param primers An evaluated \code{Primers} object.
#' @param templates A \code{Templates} object.
#' @param fname A character vector giving the file to store the report in.
#' @param settings A \code{DesignSettings} object.
#' @param sample.name An identifier for your analysis.
#' @param used.settings A named list (with fields "fw" and "rev") containing the forward/reverse used design settings.
#' @param required.cvg The required coverage ratio.
#' @return Creates an HTML file reporting on the input primers.
#' @keywords internal
#' @note
#' Creating the report requires Pandoc, rmarkdown and knitr.
setMethod("create_report", c("Primers", "Templates"), function(primers, templates, 
             fname, settings, sample.name, used.settings, required.cvg = 1) {
    mode.directionality <- get_analysis_mode(primers)
    if (length(templates) == 0 || nrow(templates) == 0 ||
        !is(templates, "Templates")) {
        warning("No available templates for creating a report; returning.")
        return()
    }
    if (length(primers) == 0 || nrow(primers) == 0 || 
        !is(primers, "Primers")) {
        warning("No available primers for creating a report; returning.")
        return()
    }
    if (is.null(sample.name)) {
        sample.name <- primers$Run[1]
    }
    if (!is(settings, "DesignSettings") ) {
        stop("Settings are invalid.")
    }
    if (any(vapply(used.settings, function(x) !is(x, "DesignSettings"), logical(1)))) {
        stop("used.settings are invalid.")
    }
    if (!"primer_coverage" %in% colnames(primers) &&
        is.null(evaluation_if_possible(primers))) {
        stop("The primers are not evaluated, so there is nothing to report. ",
            "Run check_constraints(primers, templates, settings) first, or ",
            "pass the result of design_primers().", call. = FALSE)
    }
    # create param list for comparison report
    params <- list("primers" = primers, "templates" = templates,
                "direction" = mode.directionality, "sample" = sample.name,
                "settings" = settings,
                "used_settings" = used.settings,
                "required_cvg" = required.cvg)
    render_report(params, "report.Rmd", fname)
    return()
})
#####
#' Creation of an HTML Report for Primer Comparison.
#' 
#' Creates an HTML report for comparing multiple primers.
#'
#' @param primers A list with evaluated \code{Primers} objects.
#' @param templates A list with \code{Templates} objects.
#' @param fname A character vector giving the file to store the report in.
#' @param settings A \code{DesignSettings} object.
#' @param sample.name An identifier for your analysis.
#' @param used.settings Not used for a list of primer sets.
#' @return Creates an HTML file giving a report on the comparison of the input primers.
#' @keywords internal
#' @note
#' Creating the report requires Pandoc, rmarkdown and knitr.
setMethod("create_report", c("list", "list"), function(primers, templates, 
             fname, settings, 
             sample.name = NULL, 
             used.settings = NULL) {
    mode.directionality <- sapply(primers, function(x) get_analysis_mode(x))
    # check type of primer and template data
    if (length(primers) == 0 || length(templates) == 0) {
        stop("No primer/template data was inputted.")
    }
    template.classes <- vapply(templates, function(x) class(x)[1], character(1))
    primer.classes <- vapply(primers, function(x) class(x)[1], character(1))
    if (any(template.classes != "Templates") || any(primer.classes != "Primers")) {
        stop("Check types of primers/templates.")
    }
    if (is.null(sample.name)) {
        # assume templates relate to the same sample
        sample.name <- templates[[1]]$Run[1]
    }
    if (!is(settings, "DesignSettings") ) {
        stop("Settings are invalid.")
    }
    # cvg available/evaluated set?
    cvg.available <- sapply(primers, function(x)
        "primer_coverage" %in% colnames(x) ||
            !is.null(evaluation_if_possible(x)))

    if (!all(cvg.available)) {
        stop("The primer sets ", paste(which(!cvg.available), collapse = ", "),
            " are not evaluated, so there is nothing to report. Run ",
            "check_constraints() on each set first.", call. = FALSE)
    }
    params <- list("primers" = primers, "templates" = templates,
                "direction" = mode.directionality, "sample" = sample.name,
                "settings" = settings)
    render_report(params, "report_comparison.Rmd", fname)
    return()
})

