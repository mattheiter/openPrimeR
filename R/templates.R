##########################
# Template functionalities
#########################

#' Validates a Template Object.
#'
#' Checks whether a Templates object is valid or not.
#'
#' @param object An input data frame to be checked for being a template data frame.
#' @return \code{TRUE}, if the object is valid, \code{FALSE} otherwise.
#' @keywords internal
validate_templates <-  function(object) {
    # specify minimal set of columns that should be present in a template data frame:
    errors <- NULL
    required.fields <- list("ID" = "character", "Header" = "character", 
                  "Identifier" = c("integer", "numeric"), "Sequence_Length" = c("integer", "numeric"),
                  "Group" = "character", "Allowed_Start_fw" = c("integer", "numeric"),
                  "Allowed_End_fw" = c("integer", "numeric"), "Allowed_Start_rev" = c("integer", "numeric"),
                  "Allowed_End_rev" = c("integer", "numeric"), "Allowed_fw" = "character", "Allowed_rev" = "character",
                  "Allowed_Start_fw_initial" = c("integer", "numeric"), "Allowed_End_fw_initial" = c("integer", "numeric"), 
                  "Allowed_Start_rev_initial" = c("integer", "numeric"),
                  "Allowed_End_rev_initial" = c("integer", "numeric"), "Sequence" = "character",
                  "Run" = "character")
    if (!is(object, "data.frame")) {
        errors <- c(errors, "Input was no data frame.")
        return(FALSE)
    }
    possible.fields <- NULL # don't check for additional fields here
    check.fields <- check_setting(possible.fields, object, required.fields)
    if (is.character(check.fields)) {
        errors <- c(errors, check.fields)
    }
    if (length(errors) != 0) {
        return(errors) 
    } else {
        # ensure that 'Run' is unique
        check.run <- length(unique(object$Run)) <= 1
        if (check.run) {
            return(TRUE)
        } else {
            msg <- "The 'Run' column may only contain a single unique value."
            return(msg)
        }
    }
}

#' @rdname Input
#' @name Input
#' @aliases Templates-class
#' @details
#' In the following you can find a description
#' of the most important columns that can be found
#' in an object of class \code{Templates}. Note that
#' angle brackets in the column names 
#' indicate the existence of multiple possibilities.
#' \describe{
#' \item{\code{ID}}{The identifiers of the templates.}
#' \item{\code{Identifier}}{The internal identifiers of the templates.}
#' \item{\code{Group}}{The identifiers of the groups that the templates belong to.}
#' \item{\code{Allowed_Start_<fw|rev>}}{The start of the interval in the templates
#' where binding is allowed for forward and reverse primers, respectively.}
#' \item{\code{Allowed_End_<fw|rev>}}{The end of the interval in the templates
#' where binding is allowed for forward and reverse primers, respectively.}
#' \item{\code{Allowed_<fw|rev>}}{The template sequence where binding
#' is allowed for forward and reverse primers, respectively.}
#' \item{\code{Run}}{An identifier for the set of template sequences.}
#' \item{\code{Covered_By_Primers}}{The identifiers of primers covering the templates,
#' when the template coverage has been annotated.}
#' \item{\code{primer_coverage}}{The number of primers covering the templates,
#' when the template coverage has been annotated.}
#' }
#' @return The \code{Templates} constructor returns 
#' a \code{Templates} object, an instance of a data frame.
#' @exportClass Templates
#' @export
#' @examples
#' 
#' # Load a set of templates:
#' fasta.file <- example_file("Homo_sapiens_IGH_functional_exon.fasta")
#' hdr.structure <- c("ACCESSION", "GROUP", "SPECIES", "FUNCTION")
#' template.df <- read_templates(fasta.file, hdr.structure, "|", "GROUP")
setClass("Templates",
   contains = c("data.frame"), validity = validate_templates)


setMethod("initialize", "Templates",
    function(.Object, ...) {
        # just call data frame constructor
        .Object <- callNextMethod(.Object, ...)
    }
) 
#' @rdname Input
#' @name Input
#' @aliases Templates-class
#' @export
Templates <- function(...) {
    args <- list(...)
    if (is_table_argument(args) && !is(args[[1]], "Templates") &&
        !isTRUE(validate_templates(args[[1]]))) {
        # a table with the identifier and the sequence suffices
        args[[1]] <- complete_template_table(args[[1]])
    }
    do.call(new, c("Templates", args))
}

#' cbind for Template class.
#'
#' Ensures that the cbind result has the appropriate class.
#'
#' @param ... Parameters for cbind function.
#' @return Column binded Templates data frame.
#' @keywords internal
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' template.df <- cbind(template.df, seq_len(nrow(template.df)))
cbind.Templates <- function(...) {
    df <- cbind.data.frame(...)
    df <- Templates(df)
    return(df)
}
#' rbind for Template class.
#'
#' Ensures that the rbind result has the appropriate class.
#'
#' @param ... Parameters for rbind function.
#' @return Row-binded Templates data frame.
#' @keywords internal
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' template.df <- rbind(template.df, template.df)
rbind.Templates <- function(...) {
    df <- rbind.data.frame(...)
    df <- Templates(df)
    return(df)
}

#' S4 cbind for Templates.
#'
#' S4 cbind function for Templates data frame.
#'
#' @export
#' @return Cbinded template data frame.
#' @rdname Templates-method
#' @param x The Templates data frame.
#' @param y Another data frame.
#' @keywords internal
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' template.df <- cbind2(template.df, seq_len(nrow(template.df)))
setMethod("cbind2", "Templates", 
    # need this in case of S3 dispatch fails.
    function(x, y, ...) {
        df <- cbind.data.frame(x, y, ...)
        df <- Templates(df)
        return(df)
    }
)
#' S4 rbind for Templates.
#'
#' S4 rbind function for templates.
#'
#' @export
#' @rdname Templates-method
#' @return Rbinded template data frame.
#' @keywords internal
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' template.df <- rbind2(template.df, template.df)
setMethod("rbind2", "Templates", 
    # need this in case of S3 dispatch fails.
    function(x, y, ...) {
        df <- rbind.data.frame(x, y, ...)
        df <- Templates(df)
        return(df)
    }
)

#' Slicing Operator for Templates.
#'
#' Slicing of Templates data frame object.
#'
#' @param x The Template data frame.
#' @param i The row index.
#' @param j The column index.
#' @param ... Other arguments to the slice operator.
#' @param drop Simplify data frame?
#' @exportMethod [
#' @rdname Templates-method
#' @keywords internal
#' @aliases [,Templates-method [,Templates,ANY-method
#' @return Subsetted template data frame.
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' template.df <- template.df[1:2,]
setMethod("[", c("Templates", "ANY", "ANY"),
    function(x, i, j, ..., drop = TRUE) {
        # x[i] selects rows (version 1 behaviour; the examples rely on it)
        if (missing(drop)) {
            df <- asS3(x)[i, j, ...]
        } else {
            df <- asS3(x)[i, j, ..., drop = drop]
        }
        if (is(df, "data.frame")) {
            # only set my class if we haven't simplified.
            #options("show.error.messages" = FALSE)
            t.df <- suppressWarnings(try(new("Templates", df), silent = TRUE))
            #options("show.error.messages" = TRUE)
            if (is(t.df, "try-error")) {
                # we removed some crucial columns -> No Templates object anymore.
                t.df <- asS3(df)
            }
            df <- t.df
        }
        return(df)
    }
)
#' Dollar Operator for Templates.
#'
#' Set a column in a Templates data frame.
#'
#' @exportMethod $<-
#' @rdname Templates-method
#' @param name The name of the column.
#' @param value The values of the column.
#' @return Templates with replaced column.
#' @keywords internal
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' template.df$ID[1] <- "newID"
setMethod("$<-", "Templates", 
    function(x, name, value) {
        df <- asS3(x)
        df[[name]] <- value
        df <- Templates(df)
        return(df)
    }
)
#' Removal of Partial Sequences.
#'
#' Removes partial template sequences.
#'
#' @param template.df Template data frame.
#' @param keyword Keywords indicating templates that should be excluded.
#' @return Template data frame with partial sequences removed.
#' @keywords internal
remove_seqs_by_keyword <- function(template.df, keyword = "partial") {
    if (length(keyword) == 0) {
        # nothing to remove
        return(template.df)
    }
    rm.idx <- unique(unlist(lapply(keyword, function(x) grep(tolower(x), tolower(template.df$Header), fixed = TRUE))))
    if (length(rm.idx) != 0) {
        template.df <- template.df[-rm.idx, ]
    }
    return(template.df)
}
#' Parse FASTA headers
#'
#' Parses the headers of a FASTA file.
#'
#' @param hdr The headers (> entries) of a FASTA File.
#' @param delim The delimiter used to separate distinct fields in the headers.
#' For example, \code{|} for headers such as > E.coli | GeneX | ...
#' @param hdr.str Names of the fields appearing in the header.
#' @param id.column Field in the header to be used used as an identifier for the sequences.
#' @return Data frame with structured information from the headers.
#' @keywords internal
parse_header <- function(hdr, delim, hdr.str, id.column) {
    result <- data.frame(Header = hdr, stringsAsFactors = FALSE)
    data.df <- NULL
    if (length(hdr.str) != 0 && delim != "") {
        s <- strsplit(gsub(">", "", hdr), split = delim, fixed = TRUE)
        data.df <- data.frame(matrix(rep(NA, length(hdr.str) * length(hdr)), ncol = length(hdr.str)), 
            stringsAsFactors = FALSE)
        colnames(data.df) <- hdr.str
        for (i in seq_along(s)) {
            h <- s[[i]]
            if (length(hdr.str) > length(h)) {
                my_error("TemplateHeaderStructure", "Header is too short for given header structure!")
            }
            elements <- h[seq_along(hdr.str)]
            data.df[i, ] <- elements
        }
    } else if (length(hdr.str) != 0 && delim == "") {
        # no delimiter or header structure given -> use the complete header info for the first specified field
        s <- gsub(">", "", hdr)
        data.df <- data.frame(Info = s, stringsAsFactors = FALSE)
        colnames(data.df) <- hdr.str[1]
    } 
    if (length(data.df) != 0) {
        result <- cbind(result, data.df)
    }
    if (!id.column %in% colnames(result)) {
        my_warning("TemplateIDColNotFound", paste("ID column: ", id.column, " was not found in the header of the template. Using first available header variable as ID.", 
            sep = ""))
        # the header without its '>' is the identifier
        ids <- trimws(sub("^>", "", result[, 1]))
        result <- cbind(ID = ids, result, stringsAsFactors = FALSE)
    } else {
        ids <- result[, id.column]
        if (identical(id.column, "Header")) {
            # the full header is the identifier, without its '>'
            ids <- trimws(sub("^>", "", ids))
        }
        result <- cbind(ID = ids, result, stringsAsFactors = FALSE)
    }
    # create an identifier to match to leader sequences: should be unique and be
    # present in leader file
    if (!"Group" %in% colnames(result)) {
        result$Group <- "default"
    }
    return(result)
}

#' Read Templates from FASTA or CSV Files
#'
#' Reads one or multiple files with template sequences, in FASTA or in CSV
#' format. The templates have no binding region until you assign one with
#' \code{\link{assign_binding_regions}}.
#'
#' @param fname Character vector providing either a single or multiple
#' paths to FASTA or CSV files.
#' @param hdr.structure A character vector describing the information contained
#' in the FASTA headers. In case that the headers of \code{fasta.file} contain
#' template group information, please include the keyword "GROUP" in
#' \code{hdr.structure}. If the numer of elements provided via
#' \code{hdr.structure}
#' is shorter than the actual header structure, the missing fields are ignored.
#' @param delim Delimiter for the information in the FASTA headers.
#' @param id.column Field in the header to be used as the identifier of
#' individual
#' template sequences.
#' @param rm.keywords A vector of keywords that are used to remove templates
#' whose headers contain any of the keywords.
#' @param remove.duplicates Whether duplicate sequence shall be removed.
#' @param fw.region The positional interval from the template 5' end specifying
#' the
#' binding sites for forward primers, for example \code{c(1, 30)}. By default
#' (\code{NULL}) no region is set: where the primers may bind follows from what
#' is to be expressed, see \code{\link{assign_binding_regions}}.
#' @param rev.region The positional interval from the template 3' end specifying
#' the binding sites for reverse primers (\code{c(1, 30)} are the last 30
#' bases). By default (\code{NULL}) no region is set.
#' @param gap.char The character in the input file representing gaps.
#' Gaps are automatically removed upon input and the default character is "-".
#' @param run An identifier for the set of template sequences. By default,
#' \code{run} is \code{NULL} and its value is set via \code{template.file}.
#' @rdname read_templates
#' @name read_templates
#' @aliases read_templates
#' @details
#' When loading a FASTA file with \code{read_templates},
#' the input arguments \code{hdr.structure}, \code{delim}, \code{id.column}, 
#' \code{rm.keywords}, \code{remove.duplicates}, \code{fw.region}, 
#' \code{rev.region}, \code{gap.character}, and \code{run} are utilized.
#' Most importantly, \code{hdr.structure} and \code{delim} should
#' match the FASTA header structure.
#' The templates have no binding regions unless \code{fw.region} or
#' \code{rev.region} are given or they are set with
#' \code{\link{assign_binding_regions}}. \code{\link{design_primers}} needs a
#' region for every direction that it designs; an evaluation without a region
#' takes the whole template and warns.
#' In contrast, when a CSV file is loaded with \code{read_templates},
#' the data are loaded without performing any modifications because the CSV file
#' should represent an object of class \code{\link{Templates}}, which 
#' can be stored using the \code{\link{write_templates}} function.
#'
#' @return \code{read_templates} returns a single object of class
#' \code{Templates} if a single filename was provided or a list
#' of such objects if multiple file names were provided.
#' @export
#' @examples
#' # Load templates from a FASTA file
#' fasta.file <- example_file("Homo_sapiens_IGH_functional_exon.fasta")
#' hdr.structure <- c("ACCESSION", "GROUP", "SPECIES", "FUNCTION")
#' template.df.fasta <- read_templates(fasta.file, hdr.structure, "|", "GROUP")
#' # Load mutliple FASTA files
#' fasta.files <- c(fasta.file, fasta.file)
#' template.df.fastas <- read_templates(fasta.files, hdr.structure, "|", "GROUP")
#' # Load templates from a previously stored CSV file
#' csv.file <- example_file("templates/IGH_templates.csv")
#' template.df.csv <- read_templates(csv.file)
#' # Load multiple CSV files:
#' csv.files <- c(csv.file, csv.file)
#' template.df.csvs <- read_templates(csv.files)
#' # Load a mixture of FASTA/CSV files:
#' mixed.files <- c(csv.file, fasta.file)
#' template.data <- read_templates(mixed.files)
read_templates <- function(fname, hdr.structure = NULL, delim = NULL, id.column = NULL, 
                           rm.keywords = NULL, remove.duplicates = FALSE, fw.region = NULL, 
                           rev.region = NULL, gap.char = "-", run = NULL) {

    if (length(fname) > 1) {
        template.df <- read_templates_multiple(fname, 
            hdr.structure = hdr.structure, delim = delim, 
            id.column = id.column, rm.keywords = rm.keywords,
            remove.duplicates = remove.duplicates, 
            fw.region = fw.region, rev.region = rev.region, 
            gap.character = gap.char, run = run)
    } else {
        template.df <- read_templates_single(fname, 
            hdr.structure = hdr.structure, delim = delim, 
            id.column = id.column, rm.keywords = rm.keywords,
            remove.duplicates = remove.duplicates, 
            fw.region = fw.region, rev.region = rev.region, 
            gap.character = gap.char, run = run)

    }
    return(template.df)
}
#' Read Template CSV File
#'
#' Reads an input template CSV file.
#'
#' @param fname The filename of the input template CSV file.
#'
#' @return A template data frame.
#' @keywords internal
read_templates_csv <- function(fname) {
    if (!file.exists(fname)) {
        stop("Templates CSV file at '", fname, "' could not be found.")
    }
    # columns that a table may lack are not given a class
    header <- try(names(read.csv(fname, nrows = 1)), silent = TRUE)
    classes <- c(ID = "character", Group = "character", Sequence = "character")
    if (!is(header, "try-error")) {
        classes <- classes[names(classes) %in% header]
    }
    templates <- try(read.csv(fname, stringsAsFactors = FALSE, row.names = NULL,
        colClasses = classes), silent = TRUE)
    if (is(templates, "try-error")) {
        my_error("TemplateFormatIncorrect", 
            paste0("Could not read the input file: ",
            " '", fname, "' as a CSV. Please check your input!"))
    }
    char.cols <- c("Allowed_fw", "Allowed_rev", 
                    "Covered_By_Primers", "Covered_By_Primers_fw",
                    "Covered_By_Primers_rev")
    num.cols <- c("Allowed_Start_fw","Allowed_Start_rev", 
                    "Allowed_End_fw", "Allowed_End_rev",
                    "Allowed_Start_fw_initial", "Allowed_Start_rev_initial",
                    "Allowed_End_fw_initial", "Allowed_End_rev_initial",
                    "primer_coverage", "primer_coverage_fw", 
                    "primer_coverage_rev")
    c.cols <- char.cols[char.cols %in% colnames(templates)]
    templates[c.cols] <- lapply(templates[c.cols], as.character)
    n.cols <- num.cols[num.cols %in% colnames(templates)]
    templates[n.cols] <- lapply(templates[n.cols], as.numeric)
    # set NA to empty string for character columns since "" is converted to NA by write.csv()
    templates[c.cols] <- lapply(templates[c.cols], function(x) {
        x[is.na(x)] <- ""
        x
    })
    run <- sub("^([^.]*).*", "\\1", basename(fname))
    templates <- try(Templates(complete_template_table(templates, run = run)),
        silent = TRUE)
    if (is(templates, "try-error")) {
    error_message <- attr(templates, "condition")$message
        my_error("TemplateFormatIncorrect", 
            paste0("Could not construct a 'Templates' object from the",
                " CSV input file '", fname, "'. Please check that",
                " the structure of the input file is correct. Error:, ", error_message), silent = TRUE)
    }
    return(templates)
}

#' Input of a Single Template File.
#' 
#' Read template sequences from a FASTA or CSV file.
#'
#' When supplying a FASTA file with template sequences,
#' the input arguments \code{hdr.structure}, \code{delim}, \code{id.column}, 
#' \code{rm.keywords}, \code{remove.duplicates}, \code{fw.region}, 
#' \code{rev.region}, \code{gap.character}, and \code{run} are utilized.
#' Most importantly, \code{hdr.structure} and \code{delim} should
#' match the FASTA header structure.
#' When supplying a CSV file with template sequences,
#' the data are loaded without any modification and the CSV file
#' should represent an object of class \code{\link{Templates}}, which 
#' can be stored using the \code{\link{write_templates}} function.
#'
#' @param template.file Path to a FASTA or CSV file containing the template sequences.
#' @param hdr.structure A character vector describing the information contained in the FASTA headers. In case that the headers of \code{fasta.file} contain
#' template group information, please include the keyword "GROUP" in
#' \code{hdr.structure}.
#' @param delim Delimiter for the information in the FASTA headers.
#' @param id.column Field in the header to be used as the identifier.
#' @param rm.keywords A vector of keywords that are used to remove templates whose headers contain any of the keywords.
#' @param remove.duplicates Whether duplicate sequence shall be removed.
#' @param fw.region The positional interval from the template 5' end specifying the 
#' binding sites for forward primers.
#' @param rev.region The positional interval from the template 3' end specifying
#' the binding sites for reverse primers.
#' @param gap.character The character in the input file representing gaps.
#' Gaps are automatically removed upon input.
#' @param run An identifier for the template sequences.
#' @return An object of class \code{Templates}.
#' @keywords internal
read_templates_single <- function(template.file, hdr.structure = NULL, delim = NULL, id.column = NULL, 
                           rm.keywords = NULL, remove.duplicates = FALSE, fw.region = NULL, 
                           rev.region = NULL, gap.character = "-", run = NULL) {
    if (!file.exists(template.file)) {
        stop("The template file '", template.file, "' does not exist",
            if (!startsWith(template.file, "/")) paste0(" (working directory: ",
                getwd(), ")"), ". Check the path; example files are found ",
            "with example_file().", call. = FALSE)
    }
    template.df <- try(read_templates_fasta(template.file, hdr.structure, 
                       delim, id.column, rm.keywords, remove.duplicates, 
                       fw.region, rev.region, gap.character, run), silent = TRUE)
    if (is(template.df, "try-error")) {
        fasta.error <- attr(template.df, "condition")$message
        first <- readLines(template.file, n = 1, warn = FALSE)
        is.fasta <- length(first) == 1 && startsWith(first, ">")
        # a file that starts like a FASTA file is not read as a table
        template.df <- if (is.fasta) {
            structure("", class = "try-error",
                condition = simpleError(fasta.error))
        } else {
            try(read_templates_csv(template.file), silent = TRUE)
        }
        if (is(template.df, "try-error")) {
            error_message <- attr(template.df, "condition")$message
            my_error("TemplateFormatIncorrect", 
                paste0("Unsupported template input file type or error reading data for file: '", template.file, "'. Error: ", error_message))
        }    
    }
    # check template quality: degeneration
    degen <- score_degen(strsplit(template.df$Sequence, split = ""), gap.char = gap.character)
    degen.idx <- which(degen > 2^10)
    if (length(degen.idx) > 0) {
        msg <- paste("At least one template sequence was highly degenerate.",
                    "Please check the quality of the input template sequences.",
                    "The following sequences will not be disambiguated:",
                    paste(template.df$ID[degen.idx], collapse = ","))
        my_warning("TemplateDegeneration", msg)
    }
    # ensure that IDs of templates are unique
    dup.idx <- which(duplicated(template.df$ID))
    if (length(dup.idx) != 0) {
        # make IDs unique
        non.unique.IDs <- unique(template.df$ID[dup.idx])
        for (ID in non.unique.IDs) {
            idx <- which(template.df$ID == ID)
            new.IDs <- paste0(ID,  "_", seq_along(idx))
            template.df$ID[idx] <- new.IDs
        }
        listed <- paste(utils::head(non.unique.IDs, 5), collapse = ", ")
        if (length(non.unique.IDs) > 5) {
            listed <- paste0(listed, " and ", length(non.unique.IDs) - 5,
                " more")
        }
        message(length(non.unique.IDs), " template IDs occur more than ",
            "once (", listed, ") and were renamed with the suffixes _1, _2, ...: ",
            "use the new IDs in region tables and other files that name ",
            "templates.")
    }
    return(template.df)
}
####
#' Input of Multiple Templates.
#'
#' Reads multiple template CSV/FASTA files.
#'
#' @param filenames Names of FASTA/CSV files containing template data.
#' @param hdr.structure A character vector describing the information contained in the FASTA headers. In case that the headers of \code{fasta.file} contain
#' template group information, please include the keyword "GROUP" in
#' \code{hdr.structure}.
#' @param delim Delimiter for the information in the FASTA headers.
#' @param id.column Field in the header to be used as the identifier.
#' @param rm.keywords A vector of keywords that are used to remove templates whose headers contain any of the keywords.
#' @param remove.duplicates Whether duplicate sequence shall be removed.
#' @param fw.region The positional interval from the template 5' end specifying the 
#' binding sites for forward primers.
#' @param rev.region The positional interval from the template 3' end specifying
#' the binding sites for reverse primers.
#' @param gap.character The character in the input file representing gaps.
#' Gaps are automatically removed upon input.
#' @param run An identifier for the template sequences.
#' @return A list containing objects of class \code{Templates}.
#' @keywords internal
read_templates_multiple <- function(filenames,  hdr.structure = NULL, delim = NULL, id.column = NULL, 
                           rm.keywords = NULL, remove.duplicates = FALSE, fw.region = NULL, 
                           rev.region = NULL, gap.character = "-", run = NULL) {
    data <- lapply(filenames, function(x) read_templates_single(x,
            hdr.structure = hdr.structure, delim = delim, 
            id.column = id.column, rm.keywords = rm.keywords,
            remove.duplicates = remove.duplicates, 
            fw.region = fw.region, rev.region = rev.region, 
            gap.character = gap.character, run = run))
    data <- set_run_names(data, filenames)
    return(data)
}

#' Input of Template Sequences.
#' 
#' Read template sequences from a FASTA file.
#'
#' @param fasta.file Path to a FASTA file containing the template sequences.
#' @param hdr.structure Names describing the information contained in the FASTA headers. In case that the headers of \code{fasta.file} contain
#' template group information, please include the keyword "GROUP" in
#' \code{hdr.structure}.
#' @param delim Delimiter for the information in the FASTA headers.
#' @param id.column Field in the header to be used as the identifier.
#' @param rm.keywords A vector of keywords that are used to remove templates whose headers contain any of the keywords.
#' @param remove.duplicates Whether duplicate sequence shall be removed.
#' @param fw.region The positional interval from the template 5' end specifying the 
#' binding sites for forward primers.
#' @param rev.region The positional interval from the template 3' end specifying
#' the binding sites for reverse primers.
#' @param gap.character The character in the input file representing gaps.
#' Gaps are automatically removed upon input.
#' @param run An identifier for the template sequences.
#' @return An object of class \code{Templates}.
#' @keywords internal
#' @examples
#' fasta.file <- example_file("Homo_sapiens_IGH_functional_exon.fasta")
#' hdr.structure <- c("ACCESSION", "GROUP", "SPECIES", "FUNCTION")
#' template.df <- read_templates(fasta.file, hdr.structure, "|", "GROUP")
read_templates_fasta <- function(fasta.file, hdr.structure = NULL, delim = NULL, id.column = NULL, 
                           rm.keywords = NULL, remove.duplicates = FALSE, fw.region = NULL, 
                           rev.region = NULL, gap.character = "-", run = NULL) {
    allowed.nts <- c(tolower(names(IUPAC_CODE_MAP)), gap.character)
    seqs <- my_read_fasta(fasta.file, allowed.nts)
    if (is.null(seqs)) {
        return(NULL)
    }
    if (is.null(run)) {
        # use filename w/o extension as identifier
        run <- sub("^([^.]*).*", "\\1", basename(fasta.file))
    }
    if (length(id.column) != 0) { 
        if (length(id.column) != 1) {
            stop("Please specify only a single id.column.")
        }
        id.col.ok <- id.column[1] %in% hdr.structure
        if (!id.col.ok) {
            my_error("ID_Column_Not_Found", paste0("The specified",
                "ID column  was not part of the header structure."))
        }
    } else {
        # use the first hdr.structure field as the ID if not id.col is specified
        id.column <- hdr.structure[1]
    }
    if (length(hdr.structure) != 0 && length(delim) == 0) {
        warning("Header structure provided, but no delimiter. Cannot read meta information!")
    }
    if (length(hdr.structure) == 0 && length(delim) != 0) {
        warning("Header delimiter supplied, but no header structure. Cannot read meta information!")
    }
    if (length(delim) == 0) {
        delim <- ""
    }
    if (length(hdr.structure) == 0) {
        # no hdr.structure supplied
        id.column <- "HEADER"  # use the full header as the ID column
    }
    # retrieve seqs/replace gap char
    s <- vapply(seqs, function(x) paste(x, collapse = ""), character(1))
    hdr <- sapply(seqs, function(x) attr(x, "Annot"))
    # determine IDs and groups parse hdr structure
    hdr.str <- paste(substr(hdr.structure, 1, 1), 
                substr(tolower(hdr.structure), 2, nchar(hdr.structure)), 
                        sep = "")
    id.column <- paste(substr(id.column, 1, 1), substr(tolower(id.column), 2, nchar(id.column)), 
        sep = "")  # rename according to renaming in parse.hdr.structure
    ids <- parse_header(hdr, delim, hdr.str, id.column)  # data frame from parsed header
    if (length(ids) == 0) {
        return(NULL)
    }
    d <- data.frame(ids, Identifier = seq_along(s), InputSequence = s, Sequence_Length = nchar(s), 
        stringsAsFactors = FALSE)
    rownames(d) <- NULL
    # annotate gene groups: try to parse IMGT header structure
    # headers of another structure give an error: then there are no groups
    gene.groups <- tryCatch(parse_IMGT_gene_groups(d$Group),
        error = function(e) NULL)
    if (!is.null(gene.groups)) {
        # IMGT header structure -> get some more info
        groups <- gene.groups$Gene_Group 
        if (!all(is.na(groups))) {
            d$Group <- groups
        }
    }
    # exclude partial seqs
    if (length(rm.keywords) != 0) {
        d <- remove_seqs_by_keyword(d, rm.keywords)
    }
    # exclude duplicates
    if (remove.duplicates) {
        idx <- which(duplicated(d$InputSequence))
        if (length(idx) != 0) {
            d <- d[-idx,]
        }
    }
    d$Sequence <- ungap_sequence(d$InputSequence, gap.character)
    # the region columns always exist; without a choice of the user they are empty
    given <- list(fw = fw.region, rev = rev.region)
    unset <- names(given)[lengths(given) == 0]
    first.base <- c(1, 1)
    regions <- create_uniform_leaders(
        if ("fw" %in% unset) first.base else fw.region,
        if ("rev" %in% unset) first.base else rev.region, d, gap.character)
    d <- clear_regions(cbind(d, regions), unset)
    d$Run <- run
    # re-order:
    last.cols <- c("Sequence", "InputSequence", "Run")
    cols <- setdiff(colnames(d), last.cols)
    cols <- c(cols, last.cols)
    d <- d[, cols]
    template.df <- Templates(d)
    return(template.df)
}
#' Read Sequences.
#'
#' Reads an input FASTA file.
#'
#' @param fasta.file The path to a FASTA file.
#' @param gap.character The character indicating gaps in sequences.
#' @return  A data frame with sequences.
#' @keywords internal
read_sequences <- function(fasta.file, gap.character) {
    if (length(fasta.file) == 0) {
        return(NULL)
    }
    allowed.nts <- c(tolower(names(IUPAC_CODE_MAP)), gap.character)
    seqs <- my_read_fasta(fasta.file, allowed.nts)
    s <- vapply(seqs, function(x) paste(x, collapse = ""), character(1))
    hdr <- sapply(seqs, function(x) attr(x, "Annot"))
    d <- data.frame(Identifier = seq_along(s), Header = hdr, Sequence = s, Sequence_Length = nchar(s), 
        stringsAsFactors = FALSE)
    rownames(d) <- NULL
    return(d)
}
