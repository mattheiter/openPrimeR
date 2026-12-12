# the shipped files that example_file() finds, relative to extdata
example_files_listing <- function() {
    root <- system.file("extdata", package = "openPrimeR")
    files <- list.files(root, recursive = TRUE)
    keep <- grepl("\\.(fasta|fa|csv|xml|gff3|bed)$", files, ignore.case = TRUE)
    files[keep & !grepl("^report/", files)]
}

#' Files That Ship With the Package.
#'
#' Finds the example files (templates, primer sets, regions, settings) that
#' come with the package, so that \code{system.file()} and the folder layout
#' are not needed.
#'
#' @param name The name of a file, for example
#' \code{"Homo_sapiens_TRBV_templates.fasta"}, or the end of its path when
#' several folders have a file of that name (for example
#' \code{"IGHV/Ippolito2012.fasta"}). The ending \code{.xml} may be left out
#' for the settings files. The default \code{NULL} lists the files.
#' @return For \code{name = NULL}, a character vector of the files, as paths
#' below the \code{extdata} folder of the package. Otherwise the full path of
#' the file, for \code{\link{read_templates}}, \code{\link{read_primers}},
#' \code{\link{read_settings}} and the other functions that read files. An
#' unknown or ambiguous name is an error that lists the files that come
#' closest.
#' @seealso \code{\link{Showcase}} and \code{\link{Data}} for the same data as
#' R data sets.
#' @export
#' @examples
#' # what there is
#' head(example_file())
#' # load templates and settings by name
#' fasta <- example_file("Homo_sapiens_TRBV_templates.fasta")
#' templates <- read_templates(fasta)
#' settings <- read_settings(example_file("A_Taq_PCR_design"))
example_file <- function(name = NULL) {
    files <- example_files_listing()
    if (is.null(name)) {
        return(files)
    }
    single <- is.character(name) && length(name) == 1 && !is.na(name)
    if (!single || !nzchar(name)) {
        stop("'name' should be one file name, or NULL to list the files.")
    }
    wanted <- gsub("\\\\", "/", name)
    ends_with <- function(candidates) {
        files[files %in% candidates | endsWith(files, paste0("/", candidates))]
    }
    found <- ends_with(wanted)
    if (length(found) == 0 && !grepl("\\.[A-Za-z0-9]+$", wanted)) {
        found <- ends_with(paste0(wanted, ".xml"))
    }
    if (length(found) == 0) {
        near <- files[grepl(basename(wanted), basename(files), fixed = TRUE)]
        if (length(near) == 0) {
            near <- utils::head(files, 10)
        }
        stop("There is no example file '", name, "'. Files that come ",
            "closest: ", paste(utils::head(near, 10), collapse = ", "),
            ". example_file() lists all.", call. = FALSE)
    }
    if (length(found) > 1) {
        stop("The name '", name, "' fits several example files: ",
            paste(found, collapse = ", "), ". Give more of the path, for ",
            "example '", found[1], "'.", call. = FALSE)
    }
    file.path(system.file("extdata", package = "openPrimeR"), found)
}
