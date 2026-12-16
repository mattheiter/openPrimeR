#' Validates a Primers Object.
#'
#' Checks whether a Primers object is valid or not.
#'
#' @param object An input data frame to be checked for being a primer data frame.
#' @return \code{TRUE}, if the object is valid, FALSE otherwise.
#' @keywords internal
validate_primers <-  function(object) {
    # specify minimal set of columns that should be present in a primer data frame:
    required.fields <- list("Identifier" = c("factor"), "ID" = "factor", 
                   "Forward" = "character", "Reverse" = "character",
                   "primer_length_fw" = c("integer", "numeric"), 
                   "primer_length_rev" = c("integer", "numeric"), 
                   "Direction" = "character",
                   "Run" = "character")
    possible.fields <- NULL # don't check for additional fields here
    if (!is(object, "data.frame")) {
        return("Input was no data frame.")
    }
    check.fields <- check_setting(possible.fields, object, required.fields)
    if (isTRUE(check.fields)) {
        # Check that "Run" is unique
        if (length(unique(object$Run)) <= 1) {
            return(TRUE)
        } else {
            msg <- paste0("The 'Run' column may only contain a single unique value. Observed unique values were: ", paste0(unique(object$Run), collapse = ","))
            return(msg)
        }
    } else {
        return(check.fields)
    }
}

#' @rdname PrimerEval
#' @name PrimerEval
#' @aliases check_restriction_sites
#' @return \code{check_restriction_sites} returns a data frame 
#' with possible restriction sites found in the primers.
#' @references
#' Roberts, R.J., Vincze, T., Posfai, J., Macelis, D. (2010) REBASE–a database for DNA restriction
#' and modification: enzymes, genes and genomes. Nucl. Acids Res. 38: D234-D236. http://rebase.neb.com
#' @export
check_restriction_sites <- function(primer.df, template.df, 
                            adapter.action = c("warn", "rm"), 
                            selected = NULL, only.confident.calls = TRUE,
                            updateProgress = NULL) {
    deprecate_v2("'check_restriction_sites'", "There is no replacement.")
    if (length(template.df) == 0 || nrow(template.df) == 0 || 
        !is(template.df, "Templates")) {
        stop("Need correct templates to identify restriction sites.") 
    }
    if (length(primer.df) == 0 || nrow(primer.df) == 0 || 
        !is(primer.df, "Primers")) {
            stop("Need valid primers.")
    }
    adapter.action <- match.arg(adapter.action)
    fw.idx <- which(nchar(primer.df$Forward) != 0)
    rev.idx <- which(nchar(primer.df$Reverse) != 0)
    fw.sites <- NULL
    rev.sites <- NULL
    template.seqs <- template.df$Sequence
    names(template.seqs) <- template.df$Identifier
    template.seqs <- DNAStringSet(template.seqs)
    if (length(fw.idx) != 0) {
        seqs <- DNAStringSet(primer.df$Forward[fw.idx])
        names(seqs) <- primer.df$ID[fw.idx]
        primer.seqs <- DNAStringSet(seqs)
        fw.sites <- check_restriction_sites_single(primer.seqs, template.seqs, 
                    adapter.action, 
                    direction = "fw",
                    only.confident.calls = only.confident.calls,
                    updateProgress = updateProgress)
    }
    if (length(rev.idx) != 0) {
        seqs <- primer.df$Reverse[rev.idx]
        names(seqs) <- primer.df$ID[rev.idx]
        primer.seqs <- DNAStringSet(seqs)
        template.seqs <- reverseComplement(template.seqs)
        rev.sites <- check_restriction_sites_single(primer.seqs, template.seqs, 
                    adapter.action, 
                    direction = "rev", 
                    only.confident.calls = only.confident.calls,
                    updateProgress = updateProgress)
    }
    site.df <- rbind(fw.sites, rev.sites)
    return(site.df)
}
#' Identification of Restriction Sites.
#'
#' Identifies restriction sites in a list with putative
#' restriction sites provided by \code{bad.regions} using
#' a data frame of restriction sites given by \code{DB}.

#' @param bad.regions IRanges with possible adapter sites.
#' @param DB A data frame with restriction enzyme sites.
#' @return A boolean data frame indicating the presence
#' of adapters for all considered restriction sites.
#' @keywords internal
restriction_hits <- function(bad.regions, DB) {
    bad.seqs <- unlist(lapply(bad.regions, function(x) as.character(unlist(x))))
    names(bad.seqs) <- unlist(lapply(seq_along(bad.regions), function(x) rep(names(bad.regions)[x], length(unlist(bad.regions[[x]])))))
    hits.per.enzyme <- lapply(seq_len(nrow(DB)), function(i) {
        enzyme <- as.character(DB$nam[i])
        temp <- vmatchPattern(DB$rep[i], bad.seqs, 
                max.mismatch = 0, with.indels = FALSE)
        hits <- vapply(temp, function(x) length(x) != 0, logical(1))
        if (length(hits) == 0) {
            NULL
        } else {
            hit.idx <- which(hits)
            result <- data.frame("Hit" = hits, stringsAsFactors = FALSE) 
            colnames(result)[colnames(result) == "Hit"] <- enzyme
            result
        }
    })
    hit.db <- do.call(cbind, hits.per.enzyme)
    if (length(hit.db) != 0) {
        attr(hit.db, "ID") <- names(bad.seqs)
    }
    return(hit.db)
}

#' Identification of Badly Fitting Regions.
#'
#' Identify regions in the templates where the primers are
#' not very complementary. These regions indicate possible
#' restriction enzyme adapters.
#'
#' @param primer.seqs Primer sequences.
#' @param template.seqs Template sequences.
#' @param search.hits Template substrings that agree well
#' with the input primers.
#' @return A list with putative restriction sites for every primer.
#' @keywords internal
restriction_ali <- function(primer.seqs, template.seqs, search.hits) {
    bad.regions <- vector("list", length(search.hits))
    require_packages("pwalign", "the alignment of primers to restriction sites")
    # define substitution matrix for alignment
    mat <- pwalign::nucleotideSubstitutionMatrix(match = 1, mismatch = 0, 
                                                    baseOnly = FALSE, type = "DNA")
    for (i in seq_along(search.hits)) {
        # align primer with hit region in the templates
        if (is.na(search.hits[i])) {
            next
        }
        ali <- pwalign::pairwiseAlignment(primer.seqs[i], search.hits[i],
                    substitutionMatrix = mat,
                     gapOpening = -3, gapExtension = -1, type = "global-local") # open up gaps directly
        # identify indels and non-matching regions
        # minimal number of bases of restriction 
        restrict.size <- 3
        if (length(ali@subject@indel[[1]]) != 0) {
            # there were indels -> look at the indel regions
            indel <- ali@subject@indel[[1]]
            # only select indels larger than cutoff
            sel <- indel@width >= restrict.size
            indel <- indel[sel]
            if (length(indel) != 0) {
                site <- extractAt(primer.seqs[i], indel)
                bad.regions[[i]] <- unname(site)
            }
        } else {
            # no indels -> look at the longest mismatch region
            mm.region <- unlist(pwalign::mismatch(ali@pattern))
            # discard short mismatch regions:
            if (length(mm.region) > restrict.size) { 
                # more than 3 mismatches -> consider as adapter seq
                site <- extractAt(primer.seqs[i], 
                        IRanges::IRanges(min(mm.region), max(mm.region)))
                bad.regions[[i]] <- unname(site)
            }
        }
    }
    names(bad.regions) <- names(primer.seqs)
    return(bad.regions)
}
#' Identification of Sequence Matches.
#'
#' Determines the most similar template sequence for every
#' input primer sequence. Used to identify regions for
#' alignment for the identification of restriction sites.
#'
#' @param primer.seqs Primer sequences.
#' @param template.seqs Template sequences.
#' @return A vector with the template regions matching the 
#' \code{primer.seqs} best.
#' @keywords internal
restriction_match <- function(primer.seqs, template.seqs) {
    search.hits <- rep(NA, length(primer.seqs))
    for (i in seq_along(primer.seqs)) {
        scores <- rep(Inf, length(template.seqs))
        best.ali <- NA
        for (j in seq_len(length(template.seqs))) { # n^2 * n^2 = n^4 performance ...
            # vmatchpattern doesn't support indels ...
            # max.mismatch: gives the detection limit for adapter sequences/overhang extent
            d <- matchPattern(as.character(primer.seqs[i]), 
                    as.character(template.seqs[j]), 
                    with.indels = TRUE, 
                    max.mismatch = 12)
            if (length(d@ranges) == 0) {
                # no hits
                next
            }
            # retrieve hits in the templates
            hits <- sapply(d, function(x) as.character(x))
            # determine best hit by computing distance between region of interest and pattern
            d <- drop(utils::adist(hits, as.character(primer.seqs[i])))
            # select the hit with the smallest edit distance
            sel <- which.min(d)
            scores[j] <- d[sel]
            hit <- hits[sel]
            if (scores[j] <= min(scores)) {
                best.ali <- hit
            }
        }
        search.hits[i] <- best.ali
    }
    return(search.hits)
}
#' Identification of Sequence Restriction Sites.
#'
#' Checks the input sequences \code{seqs} for the presence of
#' restriction sites. By removing the restriction sites from a primer set, 
#' it is possible to identify the coverage of the primers
#' (e.g. using \code{\link{check_constraints}}) discounting for 
#' the impact of the mismatching bases caused by the insert.
#'
#' @param primer.seqs Nucleotide sequences of primers to be checked for restriction sites in terms of a \code{DNAStringSet} object.
#' @param template.seqs A \code{DNAStringSet} object with nucleotide sequences 
#' containing the templates corresponding to \code{seqs}.
#' @param adapter.action The action to be performed when adapter sequences
#' are found. Either "warn" to issue warning about adapter sequences or
#' "rm" to remove identified adapter sequences.
#' @param direction The primer direction that is checked.
#' @param selected Names of restriction sites that are to be checked.
#' By default \code{selected} is \code{NULL} in which case all REBASE 
#' restriction sites are checked.
#' @param only.confident.calls Only output confident calls of restriction sites.
#' @param updateProgress A Shiny progress callback function.
#' @return A data frame with restriction sites, if any could be found.
#' @references
#' Roberts, R.J., Vincze, T., Posfai, J., Macelis, D. (2010) REBASE–a database for DNA restriction
#' and modification: enzymes, genes and genomes. Nucl. Acids Res. 38: D234-D236. http://rebase.neb.com
#' @keywords internal
check_restriction_sites_single <- function(primer.seqs, template.seqs, adapter.action, 
                            direction = c("fw", "rev"),
                            selected = NULL, 
                            only.confident.calls = TRUE,
                            
                            updateProgress = NULL) {

    if (length(template.seqs) == 0 || length(primer.seqs) == 0) {
        return(NULL)
    }
    if (!is(primer.seqs, "DNAStringSet")) {
        stop("Primers should be a DNAStringSet.")
    }
    if (!is(template.seqs, "DNAStringSet")) {
        stop("Primers should be a DNAStringSet.")
    }
    if (length(direction) == 0) {
        stop("Please provide the 'direction' argument.")
    }
    direction <- match.arg(direction)
    #############
    # n.b.: this approach only works if the primer makes sense at all
    # if the primer isn't really complementary to the templates, 
    # we also won't be able to find restriction sites.
    # sysdata is available within the package automatically: enzdata
    #############
    # use only restriction sites without degeneracies for simplicity..
    counts <- vapply(regmatches(enzdata$site, gregexpr("[a-z]", enzdata$site, perl=TRUE)), length, integer(1))
    sel <- which(counts == 0)
    DB <- enzdata[sel,]
    if (!is.null(selected)) {
        m <- match(selected, DB$nam)
        if (any(is.na(m))) {
            msg <- paste("Selected enzyme not available: ",
                paste(selected[is.na(m)], collapse = ", "), sep = "")
            stop(msg)
        }
        DB <- DB[m,]
    }
    if (is.function(updateProgress)) {
        detail <- "String matching"
        updateProgress(1/3, detail, "inc")
    }
    ##########
    # Confident calls: check for mismatches in the templates
    ##########
    # 1. Identify matches of primers in templates
    search.hits <- restriction_match(primer.seqs, template.seqs)
    if (is.function(updateProgress)) {
        detail <- "Aligning"
        updateProgress(1/3, detail, "inc")
    }
    # 2. Find the non-matching regions in the templates
    bad.regions <- restriction_ali(primer.seqs, template.seqs, search.hits)
    #####
    # Non-confident call: input primers
    #######
    input.regions <- vector("list", length(primer.seqs))
    names(input.regions) <- names(bad.regions)
    for (i in seq_along(primer.seqs)) {
        input.regions[[i]] <- DNAStringSetList(as.character(primer.seqs[i]))
    }
    all.regions <- list("Confident" = bad.regions, "Unconfident" = input.regions)
    if (is.function(updateProgress)) {
        detail <- "Identifying adapters"
        updateProgress(1/3, detail, "inc")
    }
    # 3. Identify whether the non-matching regions are restriction sites
    all.hits <- vector("list", length(all.regions))
    for (j in seq_along(all.regions)) {
        bad.regions <- all.regions[[j]]
        hit.db <- restriction_hits(bad.regions, DB) 
        if (is.null(hit.db)) {
            next
        }
        # 4. from all hits, only consider the common restriction sites
        common.DB <- DB[DB$common,]
        idx <- lapply(seq_len(nrow(hit.db)), function(x) which(as.logical(hit.db[x,])))
        hit.names <- lapply(idx, function(x) colnames(hit.db)[x])
        found.DB.idx <- lapply(seq_along(hit.names), function(x) idx[[x]][which(hit.names[[x]] %in% common.DB$nam)])
        no.hit.idx <- intersect(which(vapply(found.DB.idx, length, integer(1)) == 0), which(vapply(idx, length, integer(1)) != 0))
        if (length(no.hit.idx) != 0) {
            # no hit in the common restriction sites -> check for the most specific rare restriction site
            found.DB.idx[no.hit.idx] <- lapply(seq_along(no.hit.idx), function(x) idx[[no.hit.idx[x]]][which.max(nchar(DB$rep[idx[[no.hit.idx[x]]]]))])
        }
        if (length(found.DB.idx) == 0) {
            # still no hits? we're done
            next
        }
        names(found.DB.idx) <- attr(hit.db, "ID")
        hit.out <- vector("list", length(found.DB.idx))
        for (i in seq_along(found.DB.idx)) {
            if (length(found.DB.idx[[i]]) == 0) {
                # no hits found
                next
            }
            p.id <- names(found.DB.idx)[i]
            p.idx <- match(p.id, names(primer.seqs@ranges))
            out <- data.frame("Primer_Identifier" = p.id,
                              "Direction" = direction,
                              "Sequence" = unname(tolower(as.character(primer.seqs[p.idx]))),
                        "Enzyme" = as.character(DB$nam)[found.DB.idx[[i]]],
                        "Site" = tolower(DB$rep[found.DB.idx[[i]]]),
                        stringsAsFactors = FALSE)
            hit.out[[i]] <- out
        }
        hit.out <- do.call(rbind, hit.out)
        if (length(hit.out) != 0) {
            hit.out$Confidence <- names(all.regions)[j]
        }
        all.hits[[j]] <- hit.out
    }
    hit.out <- do.call(rbind, all.hits)
    # only return unique hits per primer
    hit.out <- ddply(hit.out, c("Primer_Identifier", "Sequence", "Enzyme", "Site"),
            function(x) arrange(x, substitute(Confidence))[1, ])
    if (only.confident.calls) {
        hit.out <- hit.out[hit.out$Confidence == "Confident",]
    }
    # warn about restriction sites:
    if (adapter.action == "warn") {
        # warn about restriction sites
        enzymes <- ddply(hit.out, c("Enzyme", "Site"), summarize, 
                    Identifiers = paste(substitute(Primer_Identifier), collapse = ","))
        if (nrow(enzymes) != 0) {
            out <- sapply(seq_len(nrow(enzymes)), function(x) 
                    paste("Found ", enzymes[x,"Enzyme"], " (", enzymes[x,"Site"], 
                    ") adapter in primers ", enzymes[x,"Identifiers"], 
                    ". Please check your sequences.", sep = ""))
            warning(paste(out, collapse = "\n"))
        }
    } else if (adapter.action == "rm") {
        # remove restriction sites from primers
        warning("Removal is not implemented yet.")
    }
    return(hit.out)
}
#' @rdname Input
#' @name Input
#' @aliases Primers-class
#' @section Basic columns:
#' In the following you can find a description of the most
#' important columns that can be found in objects of class \code{Primers}. 
#' Note that angular brackets indicate the existence of multiple possibilities.
#' The following columns are present when a set of primers
#' is loaded from a FASTA file using \code{\link{read_primers}}:
#' \describe{
#' \item{\code{ID}}{The identifiers of the primers.}
#' \item{\code{Identifier}}{The internal identifiers of the primers.}
#' \item{\code{Forward}}{The sequences of forward primers.}
#' \item{\code{Reverse}}{The sequences of reverse primers.}
#' \item{\code{primer_length<fw|rev>}}{The lengths of
#' forward and reverse primer sequences, respectively.}
#' \item{\code{Direction}}{Either 'fw' for forward primers,
#' 'rev' for reverse primers, or 'both' for a primer pair.}
#' \item{\code{Degeneracy_<fw|rev>}}{The degeneracy (ambiguity) of
#' forward and reverse primers, respectively.}
#' \item{\code{Run}}{An identifier describing the primer set.}
#' }
#'
#' @section Thermodynamic columns:
#' Free energies are in kcal/mol, computed with Primer3's thermodynamics code
#' at the salt and primer concentrations of the settings:
#' \describe{
#' \item{\code{Tm_C_<fw|rev>}, \code{DeltaH_<fw|rev>}, \code{DeltaS_<fw|rev>}}{
#' The melting temperature in degrees Celsius (for an ambiguous primer, of the
#' variant with the lowest one), and the enthalpy and entropy of the duplex.}
#' \item{\code{melting_temp}, \code{melting_temp_diff}}{The lowest melting
#' temperature in the set and the largest difference between melting temperatures.}
#' \item{\code{Structure_deltaG}, \code{Structure_deltaG_<fw|rev>}}{The free
#' energy of the most stable hairpin at 37 degrees Celsius (0 if there is none).}
#' \item{\code{Self_Dimer_DeltaG}, \code{Cross_Dimer_DeltaG}}{The free energy
#' of the most stable self dimer and cross dimer at 37 degrees Celsius.}
#' \item{\code{annealing_DeltaG}}{The free energies of binding to the
#' templates at 37 degrees Celsius, one for each covered template.}
#' }
#'
#' @section Coverage-related columns:
#' The following columns are only available in an object of
#' class \code{Primers} after primer coverage
#' has been computed, that is after \code{\link{check_constraints}}
#' has been called with the active \code{primer_coverage} constraint. Computed coverage
#' values relating solely to string matching are indicated by the prefix
#' \code{Basic_}, while columns without this prefix relate to the coverage after
#' applying the constraints formulated via \code{CoverageConstraints}.
#' Information on off-target coverage events are indicated by
#' the \code{Off_} prefix, while on-target coverage events do not carry
#' this prefix.
#' 
#' \describe{
#' \item{\code{primer_coverage}}{The number of templates that are
#' covered by the primers. Note that if a primer set contains
#' primers of both directions, a template is only considered covered
#' if it is covered by primers of both directions.}
#' \item{\code{Coverage_Ratio}}{The ratio of templates that are covered by the primers.}
#' \item{\code{Binding_Position_Start_<fw|rev>}}{The upstream position in the 
#' templates where forward and reverse primers respectively bind.}
#' \item{\code{Binding_Position_End_<fw|rev>}}{The downstream position in the templates where forward and reverse primers respectively bind.}
#' \item{\code{Relative_<Forward|Reverse>_Binding_Position_<Start|End>_<fw|rev>}}{
#' The binding upstream (\code{Start}) or downstream (\code{End}) positions 
#' of the primers relative to the forward (\code{Forward})
#' or reverse (\code{Reverse}) binding regions, either for 
#' forward (\code{fw}) or reverse primers (\code{rev}).}
#' \item{\code{Binding_Region_Allowed}}{Whether a coverage event
#' occurred in the target binding region or not. If the allowed
#' off-target ratio was set to 0 only coverage events within the 
#' the target region are reported.}
#' \item{\code{Nbr_of_mismatches_<fw|rev>}}{The number of mismatches
#' of forward and reverse primer coverage events, respectively.}
#' \item{\code{Mismatch_pos_<fw|rev>}}{The position of mismatches
#' for forward and reverse coverage events, respectively. Mismatch
#' positions are reported relative to the 3' end, that is, position
#' 1 indicates a mismatch in the last base of a primer.}
#' }
#' 
#' @section Constraint-related columns:
#' Each constraint that is considered when calling \code{\link{check_constraints}}
#' gives rise to at least one column in the provided \code{Primers} object.
#' Due to the large number of possible constraints, we will limit our description
#' to the \code{gc_clamp} constraint. Once the GC clamp property has been computed,
#' the \code{gc_clamp_fw} column contains the length of the GC clamp for forward 
#' primers and \code{gc_clamp_rev} the corresponding length for reverse primers.
#' Whether the desired extent of the GC clamp was obtained by a primer
#' is indicated by \code{constraint_values} (\code{constraint == "gc_clamp"}):
#' \code{passed} is \code{TRUE} when the GC clamp constraint was fulfilled and
#' \code{FALSE} when it was broken.
#' To identify whether all required constraints were fulfilled by a primer,
#' the \code{constraints_passed} column can be used. It contains \code{TRUE}
#' if all \code{active.constraints} used by \code{\link{check_constraints}} were fulfilled
#' and \code{FALSE} otherwise.
#'
#' @return The \code{Primers} constructor returns an object of 
#' class \code{Primers}.
#' @exportClass Primers
#' @export
#' @examples
#' 
#' # Load a set of primers
#' primer.location <- example_file("IGHV/Ippolito2012.fasta")
#' primer.df <- read_primers(primer.location, "_fw", "_rev")
setClass("Primers",
   contains = c("data.frame"), validity = validate_primers)


setMethod("initialize", "Primers",
    function(.Object, ...) {
        # just call data frame constructor
        Object <- callNextMethod(.Object, ...)
    }
) 
#' @rdname Input
#' @name Input
#' @aliases Primers-class
#' @export
Primers <- function(...) {
    args <- list(...)
    if (is_table_argument(args) && !is(args[[1]], "Primers") &&
        !isTRUE(validate_primers(args[[1]]))) {
        # a table with the identifier and the sequences suffices
        args[[1]] <- complete_primer_table(args[[1]])
    }
    do.call(new, c("Primers", args))
}

my_format_df <- function (x) {
    if (is.atomic(x) && !is.null(x)) {
        stop("Internal structure doesn't seem to be a list. Possibly corrupt data.frame.")
    }
    classes <- unlist(lapply(x, class))
    factor.idx <- which(classes == "factor")
    for (i in factor.idx) {
        x[, i] <- as.character(x[, i])
    }
    char.trunc <- function(x, trunc.char = 20) {
        trunc.char <- max(0L, as_count(trunc.char[1L]), na.rm=TRUE)
        if (!is.character(x) || trunc.char <= 0L) return(x)
        idx <- which(nchar(x) > trunc.char)
        x[idx] <- paste(substr(x[idx], 1L, as.integer(trunc.char)), "...", sep="")
        x
    }
    # truncate all strings
    classes <- unlist(lapply(x, class))
    string.idx <- which(classes == "character")
    for (i in string.idx) {
        x[, i] <- char.trunc(x[,i])
    }
    return(x)
}

my_show_df <- function(x, topn = 3,
                       nrows = 6) {
    # topn  - print the top topn and bottom topn rows with '---' inbetween 
    # nrows - if x is <= nrows, the whle table is printed
    if (!is.numeric(nrows)) nrows <- 10
    if (!is.infinite(nrows)) nrows <- as.integer(nrows)
    if (nrows <= 0L) return(invisible())   # ability to turn off printing
    if (!is.numeric(topn)) topn <- 5
    topnmiss <- missing(topn)
    topn <- max(as.integer(topn),1L)
    if (nrow(x) == 0L) {
        if (length(x)==0L)
           cat(paste0("Empty object of class '", class(x), "'.\n"))
        else
           cat(paste0("Object of class '", class(x), "' without any rows.\n"))
        return(invisible())
    }
    if (topn*2<nrow(x) && (nrow(x)>nrows || !topnmiss)) {
        toprint <- rbind(head(x, topn), tail(x, topn))
        rn <- c(seq_len(topn), seq.int(to=nrow(x), length.out=topn))
        printdots <- TRUE
    } else {
        toprint <- x
        rn <- seq_len(nrow(x))
        printdots <- FALSE
    }
    toprint <- my_format_df(x) # modify data frame to have only character classes 
    rownames(toprint) <- seq_len(nrow(toprint))
    if (is.null(names(x)) | all(names(x) == "")) colnames(toprint) <- rep("", ncol(toprint))
    if (printdots) {
        toprint <- rbind(head(toprint,topn),"---" = "",tail(toprint,topn))
        rownames(toprint) <- format(rownames(toprint),justify="right")
        print(toprint,right=TRUE)
        return(invisible())
    }
    if (nrow(toprint)>20L)
        # repeat colnames at the bottom if more than 20 rows are printed
        toprint <- rbind(toprint,matrix(colnames(toprint),nrow=1))
    print(toprint,right=TRUE)
    invisible()
}

#' cbind for Primers class.
#'
#' Ensures that the cbind result has the appropriate class.
#'
#' @param ... Parameters for cbind function.
#' @return Column binded Primers data frame.
#' @keywords internal
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- cbind(primer.df, primer.df)
cbind.Primers <- function(...) {
    df <- cbind.data.frame(...)
    attr(df, "evaluation") <- NULL  # it described the parts
    df <- Primers(df)
    return(df)
}
#' S4 cbind for Primers.
#'
#' S4 cbind function for Primers.
#'
#' @export
#' @rdname Primers-method
#' @param x The Primers data frame.
#' @param y Another data frame.
#' @return Cbinded primer data frame.
#' @keywords internal
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- cbind2(primer.df, seq_len(nrow(primer.df)))
setMethod("cbind2", c(x = "Primers", y = "ANY"),
    # need this in case of S3 dispatch fails.
    function(x, y, ...) {
        df <- cbind.data.frame(x, y, ...) # packages should not call .Internal()?
        attr(df, "evaluation") <- NULL  # it described the parts
        df <- Primers(df)
        return(df)
    }
)
#' S4 rbind for Primers.
#'
#' S4 rbind function for Primers.
#'
#' @export
#' @return Rbinded primer data frame.
#' @rdname Primers-method
#' @keywords internal
setMethod("rbind2", c(x = "Primers", y = "ANY"),
    # need this in case of S3 dispatch fails.
    function(x, y, ...) {
        df <- rbind.data.frame(x, y, ...)
        attr(df, "evaluation") <- NULL  # it described the parts
        df <- Primers(df)
        return(df)
    }
)
#' rbind for Primers class.
#'
#' Ensures that the rbind result has the appropriate class.
#'
#' @param ... Parameters for rbind function.
#' @return Row-binded Primers data frame.
#' @keywords internal
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- rbind(primer.df, primer.df)
rbind.Primers <- function(...) {
    parts <- list(...)
    if (any(vapply(parts, function(x) "Partner" %in% names(x), logical(1)))) {
        parts <- align_partner_parts(parts)
    }
    df <- do.call(rbind.data.frame, parts)
    attr(df, "evaluation") <- NULL  # it described the parts
    df <- carry_evaluation(Primers(df), list(...))
    return(df)
}

#' Slicing Operator for Primers.
#'
#' Slices a Primers data frame.
#'
#' @param x The Primers data frame.
#' @param i The row index.
#' @param j The column index.
#' @param ... Other arguments to the slice operator.
#' @param drop Simplify data frame?
#' @exportMethod [
#' @rdname Primers-method
#' @return Subset of primer data frame.
#' @keywords internal
#' @aliases [,Primers-method [,Primers,ANY-method
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- primer.df[1:2,]
setMethod("[", c("Primers", "ANY", "ANY"),
    function(x, i, j, ..., drop = TRUE) {
        # x[i] selects rows (version 1 behaviour; the examples rely on it)
        if (missing(drop)) {
            df <- asS3(x)[i, j, ...]
        } else {
            df <- asS3(x)[i, j, ..., drop = drop]
        }
        if (is(df, "data.frame")) {
            # the evaluation describes the whole set: the rows get their own
            attr(df, "evaluation") <- NULL
            # only set my class if we haven't simplified.
            #options("show.error.messages" = FALSE)
            p.df <- suppressWarnings(try(new("Primers", df), silent = TRUE))
            #options("show.error.messages" = TRUE)
            if (is(p.df, "try-error")) {
                # removed crucial columns -> turn into data frame
                p.df <- asS3(df)
            } else if (missing(j)) {
                p.df <- carry_evaluation(p.df, list(x))
            }
            df <- p.df
        }
        return(df)
    }
)
#' Dollar Operator for Primers.
#'
#' Stores data in a column of a Primers data frame.
#'
#' @exportMethod $<-
#' @rdname Primers-method
#' @param name The name of the column.
#' @param value The values of the column.
#' @return Primer data frame with replaced column.
#' @keywords internal
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df$Forward[1] <- "ctagcgggaccg"
setMethod("$<-", "Primers", 
    function(x, name, value) {
        df <- asS3(x)
        df[[name]] <- value
        df <- Primers(df)
        return(df)
    }
)
#' Updates the Primer Coverage.
#'
#' Updates the most important columns in a primer data frame according to the selected
#' coverage definition. Only coverage events with less or equal than the allowed number of
#' mismatches according to the selected coverage definition will be retained.
#'
#' @param primer.df A \code{Primers} object.
#' @param template.df A \code{Templates} object.
#' @param allowed.mismatches A numeric giving the maximal number of allowed.mismatches.
#' @param cvg.definition The definition of coverage to be used, either "constrained" or "basic".
#' @return A primer data frame with modified coverage information.
#' @keywords internal
update_primer_cvg <- function(primer.df, template.df, allowed.mismatches, cvg.definition = c("constrained", "basic")) {
    # note: only updates primer_coverage, covered_seqs, not binding positions etc.
    # Consider only coverage events with <= allowed.mismatches and according to the provided cvg.definition
    if (length(primer.df) == 0 || nrow(primer.df) == 0) {
        # nothing to update ..
        return(primer.df)
    }
    mode.directionality <- get_analysis_mode(primer.df)
    cvg.definition <- coverage_definition(cvg.definition)
    mm.info <- prepare_mm_plot(primer.df, template.df)
    # select events according to selected cvg.definition and number of mismatches only
    df <- mm.info[mm.info$Coverage_Type == cvg.definition & mm.info$Number_of_mismatches <= allowed.mismatches, ]
    ##################
    # just move from mismatch rep to coverage rep
    ddf <- mm_summary(df, c("Primer", "Direction", "Template", "Group"))
    #####
    if (mode.directionality == "both") {
        # remove individual binding events
        # for pairs of primers: presence of any other other direction is fine for cvg
        key <- paste(ddf$Template, ddf$Group, sep = "\r")
        dir.count <- tapply(ddf$Direction, key, function(x) length(unique(x)))
        # all events of a template that only one direction covers
        one.direction <- names(dir.count)[dir.count <= 1]
        ddf <- ddf[!key %in% one.direction, , drop = FALSE]
    }
    # for primers of both directions: they were replicated (fw+both) earlier, need to select events were pairs are present and then select the individual primer once again
    both.sel <- which(primer.df$Direction[match(ddf$Primer, primer.df$ID)] == "both")
    dff.both <- mm_summary(ddf[both.sel, , drop = FALSE], c("Primer", "Template"), "Group")
    dff.single <- ddf[setdiff(seq_len(nrow(ddf)), both.sel), c("Primer", "Template", "Group")]
    dff <- rbind(dff.both[, c("Primer", "Template", "Group")], dff.single)
    ##########
    covered <- split(as.character(dff$Template), dff$Primer, drop = TRUE)
    cvd <- data.frame(Primer = names(covered),
        Covered_Seqs = vapply(covered, paste, character(1), collapse = ","),
        stringsAsFactors = FALSE)
    m <- match(cvd$Primer, primer.df$ID)
    new.df <- data.frame(ID = primer.df$ID, Covered_Seqs = "", primer_coverage = 0,
                         stringsAsFactors = FALSE)
    if (length(m) != 0) { # we found coverage events for our selection
        # set corresponding entries in new.df to updated values
        cvd.identifier <- unlist(lapply(strsplit(cvd$Covered_Seqs, split = ","), function(x) paste(template.df$Identifier[match(x, template.df$ID)], collapse = ",")))
        new.df[m, 'Covered_Seqs'] <- cvd.identifier
        new.df[m, 'primer_coverage'] <- vapply(strsplit(cvd.identifier, split = ","), length, integer(1))
    }
    # update primer data frame with new values
    new.primer.df <- primer.df
    new.primer.df[, colnames(new.df)] <- new.df
    return(new.primer.df)
}

#' Plot Where the Primers Bind
#'
#' Plots the binding sites of the primers along the templates, with the binding
#' region and the side of the amplicon.
#'
#' @param primers Either a single \code{Primers} object with evaluated primer
#' coverage
#' or a list containing such \code{Primers} objects.
#' @param templates If \code{primers} is a \code{Primers} object,
#' \code{templates} should be a \code{Templates} object.
#' If \code{primers} is a list, then \code{templates} should be a list of
#' \code{Templates} objects, or one \code{Templates} object for all sets. The
#' names of the list label the sets (else their \code{Run}).
#' @param direction The directionality of primers to be plotted. This can either
#' be "both" to plot primers of both directions (the default), "fw" to plot
#' only forward primers, or "rev" to plot only reverse primers.
#' @param group Optional identifiers of template groups for which binding events
#' should
#' be determined. By default, \code{group} is set to \code{NULL} such that
#' all templates are considered.
#' @param relation Whether binding positions are computed relative to forward
#' ("fw")
#' or reverse ("rev") binding regions. The default is "fw".
#' @param region.names Character vector of length 2 providing the names
#' of the binding and amplification region.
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
#' @rdname plot_primer_binding_regions
#' @name plot_primer_binding_regions
#' @aliases plot_primer_binding_regions
#' @return \code{plot_primer_binding_regions} returns a plot of the primer binding regions.
#' @export
#' @include templates.R
#' @examples
#' 
#' # Primer binding regions of a single primer set
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- check_constraints(primer.df, template.df, settings)
#' p <- plot_primer_binding_regions(primer.df, template.df)
#' # Primer binding regions of multiple primer sets
#' data(Comparison)
#' primer.data <- Comparison$primers
#' template.data <- Comparison$templates
#' settings <- Comparison$settings
#' template.data <- template.data[1:5]
#' primer.data <- Map(check_constraints, primer.data[1:5], template.data,
#'                    MoreArgs = list(settings = settings))
#' p.comp <- plot_primer_binding_regions(primer.data[1:3], template.data[1:3])
setGeneric("plot_primer_binding_regions", 
    function(primers, templates, direction = c("both", "fw", "rev"), 
        group = NULL, relation = c("fw", "rev"), 
        region.names = c("Binding region", "Extension side (amplicon)"), ...) {
        given <- unpack_design(primers, if (!missing(templates)) templates)
        primers <- given$primers
        templates <- given$templates
        primers <- without_partners(primers)
        standardGeneric("plot_primer_binding_regions")
})
#' Plot of Primer Binding Regions for a Single Primer Set.
#'
#' Plots the primer binding regions in the templates.
#'
#' @param primers An object of class \code{Primers} with annotated
#' primer coverage.
#' @param templates An object of class \code{Templates} providing the
#' template sequences corresponding to \code{primers}. 
#' @param direction Primer direction
#' @param group The template groups for which binding events should
#' be determined. By default, \code{group} is set to \code{NULL} such that
#' all templates are considered.
#' @param relation A character vector specifying whether binding region data shall
#' be plotted relative to the forward (\code{fw}) or reverse (\code{rev}) 
#' target binding regions.
#' @param region.names Names for the primer binding region and the amplified region.
#' @return A histogram of primer binding regions.
#' @keywords internal
setMethod("plot_primer_binding_regions", 
    signature(primers = "Primers", templates = "Templates"),
    function(primers, templates,
        direction = c("both", "fw", "rev"), group = NULL, 
        relation = c("fw", "rev"), 
        region.names = c("Binding region", "Extension side (amplicon)")) {
        require_packages("ggplot2", "plotting")
        
        relation <- match.arg(relation)
        direction <- match.arg(direction)
        if (length(primers) == 0 && nrow(primers) == 0) {
            return(NULL)
        }
        if (!is(primers, "Primers")) {
            stop("Please input a valid primers object.")
        }
        if (covers_nothing(primers)) {
            return(NULL)
        }
        primer.data <- list(primers)
        names(primer.data) <- unique(primers$Run)
        p <- plot_primer_binding_regions(primer.data, list(templates),
                direction, group, relation, region.names = region.names)
        return(p)
})
create_region_boxes <- function(primers, templates, relation, region.names, ymin, ymax, xmax) {
    regions <- vector("list", length(templates)) # binding regions
    if (relation == "fw") {
        for (i in seq_along(templates)) {
            template.df <- templates[[i]]
            region.extents <- template.df$Allowed_End_fw_initial - template.df$Allowed_Start_fw_initial
            idx <- which.max(region.extents)
            s <- template.df$Allowed_Start_fw_initial[idx]
            e <- template.df$Allowed_End_fw_initial[idx]
            e.now <- template.df$Allowed_End_fw[idx]
            s.now <- template.df$Allowed_Start_fw[idx]
            delta <- e.now - e
            rel.binding.start <- -(e.now - s.now) - 1
            rect.x.leader <- -((e-s) + delta) - 1
            rect.x.leader.end <- rect.x.leader + e - s
            region.info.l <- data.frame("Region" = region.names[1], "xmin" = rect.x.leader, "xmax" = rect.x.leader.end, "ymin" = ymin, "ymax" = ymax)
            region.info.t <- data.frame("Region" = region.names[2], "xmin" = rect.x.leader.end + 1, "xmax" = xmax, "ymin" = ymin, "ymax" = ymax)
            region.df <- rbind(region.info.l, region.info.t)
            region.df$Run <- primers[[i]]$Run[1]
            region.df$RelStartPosition <- rel.binding.start
            regions[[i]] <- region.df 
            #binding.starts[[i]] <- data.frame("Run" = names(primer.data)[i], "Position" = rel.binding.start)
        }
    } else {
        for (i in seq_along(templates)) {
            template.df <- templates[[i]]
            region.extents <- template.df$Allowed_End_rev_initial - template.df$Allowed_Start_rev_initial
            idx <- which.max(region.extents)
            seq.len <- nchar(template.df$Sequence[idx])
            s <- seq.len - template.df$Allowed_Start_rev_initial[idx] + 1
            e <- seq.len - template.df$Allowed_End_rev_initial[idx] + 1
            e.now <- seq.len - template.df$Allowed_End_rev[idx] + 1
            s.now <- seq.len - template.df$Allowed_Start_rev[idx] + 1
            # positive delta: binding region has to be shifted back (negative), negative delta: binding region has to be shifted forward (positive)
            delta <- s - s.now
            rel.binding.start <- e.now - s.now - 1
            ########
             rect.x.leader <- -((e-s) + delta) - 1
            rect.x.leader.end <- rect.x.leader + e - s
            #########
            rect.x.leader <- -(s - e + delta) - 1
            rect.x.leader.end <- rect.x.leader - e + s
            region.info.l <- data.frame("Region" = region.names[1], "xmin" = rect.x.leader, "xmax" = rect.x.leader.end, "ymin" = ymin, "ymax" = ymax)
            region.info.t <- data.frame("Region" = region.names[2], "xmin" = rect.x.leader.end + 1, "xmax" = xmax, "ymin" = ymin, "ymax" = ymax)
            region.df <- rbind(region.info.l, region.info.t)
            region.df$Run <- primers[[i]]$Run[1]
            region.df$RelStartPosition <- rel.binding.start
            regions[[i]] <- region.df 
            #binding.starts[[i]] <- data.frame("Run" = names(primer.data)[i], "RelStartPosition" = rel.binding.start)
        }
    }
    region.df <- do.call(rbind, regions)
    return(region.df)
}
#' Plot of Primer Binding Regions for Multiple Sets.
#'
#' Plots the primer binding regions for every primer set.
#'
#' @param primers List with primer data frames.
#' @param templates List with template data frames.
#' @param direction Direction of primers.
#' @param group Template groups to plot.
#' This defaults to plotting all groups.
#' @param relation Plot binding region relative to forward binding region or reverse?
#' @param region.names Names for the primer binding region and the amplified region.
#' @param highlight.set Primer sets to highlight in the plot.
#' @return A plot for primer binding region comparison.
#' @keywords internal
setMethod("plot_primer_binding_regions", 
    signature(primers = "list", templates = "list"),
    function(primers, templates,
        direction = c("both", "fw", "rev"), group = NULL, 
        relation = c("fw", "rev"), 
        region.names = c("Binding region", "Extension side (amplicon)"), 
        highlight.set = NULL) {
        require_packages("ggplot2", "plotting")

    if (length(region.names) != 2) {
        stop("Need 2 region names.")
    }
    direction <- match.arg(direction)
    relation <- match.arg(relation)
    # forward and reverse primers bind at different ends of the templates: each
    # direction is drawn in its own panel, in the orientation of its primers
    views <- if (direction == "both") {
        list(list(dir = "fw", rel = "fw", label = "Forward primers"),
            list(dir = "rev", rel = "rev", label = "Reverse primers"))
    } else {
        list(list(dir = direction, rel = relation, label = NULL))
    }
    templates <- lapply(templates, whole_regions)
    collected <- binding_site_panels(primers, templates, views, group,
        region.names)
    plot.df <- collected$sites
    if (is.null(plot.df)) {
        say("There are no binding sites of ", direction, " primers to ",
            "plot.")
        return(NULL)
    }
    if (length(highlight.set) != 0) {
        # check whether highlight set is specified correctly
        m <- match(highlight.set, plot.df$Set)
        na.idx <- which(is.na(m))
        if (length(na.idx) != 0) {
            msg <- paste("Highlight set not available in data:",
                paste(highlight.set[na.idx], collapse = ","))
            warning(msg)
            highlight.set <- highlight.set[!is.na(m)]
        }
    }
    depth <- binding_depth(plot.df)
    zones <- binding_zones(collected$regions, region.names, plot.df)
    p <- ggplot2::ggplot(depth) +
        ggplot2::geom_rect(data = zones[zones$zone == 1, ],
            ggplot2::aes(xmin = .data[["xmin"]], xmax = .data[["xmax"]],
                ymin = -Inf, ymax = Inf), fill = "#E3EEF8") +
        ggplot2::geom_rect(data = zones[zones$zone == 2, ],
            ggplot2::aes(xmin = .data[["xmin"]], xmax = .data[["xmax"]],
                ymin = -Inf, ymax = Inf), fill = "#FBEBDB") +
        ggplot2::geom_text(data = zones, ggplot2::aes(
            x = (.data[["xmin"]] + .data[["xmax"]]) / 2, y = Inf,
            label = sub(" \\(", "\n(", .data[["Region"]])), vjust = 1.3,
            lineheight = 0.9, size = 3.4, colour = "grey30") +
        ggplot2::geom_col(ggplot2::aes(x = .data[["Position"]],
            y = .data[["Sites"]]), width = 1, fill = "#0072B2") +
        ggplot2::scale_y_continuous(
            expand = ggplot2::expansion(mult = c(0, 0.3)),
            limits = c(0, NA)) +
        ggplot2::scale_x_continuous(breaks = position_breaks) +
        ggplot2::labs(title = "Where the primers bind",
            subtitle = paste("Binding sites of all primers along the",
                "templates (reverse primers: counted from the 3' end)"),
            x = "Position in the template (bases)", y = "Binding sites") +
        theme_openprimer()
    if (length(unique(plot.df$Run)) > 1) {
        stacked <- length(views) > 1 && length(primers) == 1
        p <- p + ggplot2::facet_wrap(~Run, ncol = if (stacked) 1 else 2)
    }
    if (length(highlight.set) != 0) {
        highlights <- data.frame(Run = unique(plot.df$Run[
            plot.df$Set %in% highlight.set]))
        p <- p + ggplot2::geom_rect(data = highlights, ggplot2::aes(
            xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
            fill = "red", alpha = 0.1)
    }
    return(p)
})

#' Binding Sites of Several Sets and Directions
#'
#' Collects the binding sites and the binding regions of the panels of the
#' binding site plot: one panel for every set and view (direction).
#'
#' @param primers,templates Lists of primer sets and template sets.
#' @param views A list of lists with \code{dir}, \code{rel} and \code{label}
#' (\code{NULL} to name the panel after the set).
#' @param group The template groups.
#' @param region.names Names of the two regions.
#' @return A list with \code{sites} (\code{Run} is the panel, \code{Set} the
#' primer set, \code{xmin}, \code{xmax} and \code{Count} the sites; \code{NULL}
#' without sites) and \code{regions}, the binding regions of the panels.
#' @keywords internal
binding_site_panels <- function(primers, templates, views, group,
    region.names) {
    sites <- list()
    regions <- list()
    for (view in views) {
        for (i in seq_along(primers)) {
            found <- primer_binding_regions_data(primers[[i]], templates[[i]],
                view$dir, group, view$rel, coordinates = "template")
            if (length(found) == 0 || nrow(found) == 0) {
                next
            }
            set <- primers[[i]]$Run[1]
            panel <- if (is.null(view$label)) {
                set
            } else if (length(primers) == 1) {
                view$label
            } else {
                paste0(set, ": ", tolower(view$label))
            }
            # the sites of one primer at one place, counted
            found <- stats::aggregate(list(Count = rep(1, nrow(found))),
                list(ID = as.character(found$ID), Start = found$Start,
                    End = found$End), sum)
            found <- data.frame(ID = found$ID, xmin = found$Start,
                xmax = found$End, Count = found$Count, Run = panel, Set = set,
                stringsAsFactors = FALSE)
            sites[[length(sites) + 1]] <- found
            regions[[length(regions) + 1]] <- template_regions(
                templates[[i]], view$rel, panel, group)
        }
    }
    if (length(sites) == 0) {
        return(list(sites = NULL, regions = NULL))
    }
    sites <- do.call(rbind, sites)
    sites$Run <- factor(sites$Run, levels = unique(sites$Run))
    list(sites = sites, regions = do.call(rbind, regions))
}

# axis ticks for positions that start at 1: 1, then the round numbers
position_breaks <- function(limits) {
    ticks <- pretty(limits, 8)
    ticks <- ticks[ticks > 1 & ticks >= limits[1] & ticks == round(ticks)]
    step <- if (length(ticks) > 1) ticks[2] - ticks[1] else 1
    if (length(ticks) > 0 && ticks[1] - 1 < step / 3) {
        ticks <- ticks[-1]
    }
    c(1, ticks)
}

#' Number of Binding Sites over the Positions
#'
#' Counts, for every position, the binding sites of all primers of a set that
#' cover it. The identity of the primers does not matter here, so that the
#' result does not grow with the number of primers.
#'
#' @param plot.df Binding sites with \code{Run}, \code{xmin}, \code{xmax} and
#' \code{Count}.
#' @return A data frame with \code{Run}, \code{Position} and \code{Sites}.
#' @keywords internal
binding_depth <- function(plot.df) {
    from <- min(plot.df$xmin)
    to <- max(plot.df$xmax)
    positions <- seq.int(from, to)
    depth <- lapply(split(plot.df, as.character(plot.df$Run)), function(df) {
        change <- numeric(length(positions) + 1)
        for (i in seq_len(nrow(df))) {
            lo <- df$xmin[i] - from + 1
            hi <- df$xmax[i] - from + 1
            change[lo] <- change[lo] + df$Count[i]
            change[hi + 1] <- change[hi + 1] - df$Count[i]
        }
        data.frame(Run = df$Run[1], Position = positions,
            Sites = cumsum(change)[seq_along(positions)])
    })
    out <- do.call(rbind, depth)
    rownames(out) <- NULL
    out
}

#' Zones of the Binding Site Plot
#'
#' The binding region and the extension side of it, for every set.
#'
#' @param regions The binding regions of the panels, see
#' \code{template_regions}.
#' @param region.names Names of the two regions.
#' @param plot.df The binding sites, to get the extent of the axis.
#' @return A data frame with \code{Run}, \code{Region}, \code{zone},
#' \code{xmin} and \code{xmax}.
#' @keywords internal
binding_zones <- function(regions, region.names, plot.df) {
    runs <- levels(plot.df$Run)
    zones <- lapply(runs, function(run) {
        box <- regions[regions$Run == run, ]
        sites <- plot.df[plot.df$Run == run, ]
        from <- min(c(box$start, sites$xmin))
        to <- max(box$end, na.rm = TRUE)
        end <- max(to + 50, sites$xmax)
        rbind(data.frame(Run = run, Region = region.names[1], zone = 1,
                xmin = from - 0.5, xmax = to + 0.5),
            data.frame(Run = run, Region = region.names[2], zone = 2,
                xmin = to + 0.5, xmax = end + 0.5))
    })
    zones <- do.call(rbind, zones)
    zones$Run <- factor(zones$Run, levels = runs)
    zones
}

#' Binding Regions in the Positions of the Templates
#'
#' @param templates A \code{Templates} object.
#' @param relation \code{fw}: positions counted from the 5' end; \code{rev}:
#' from the 3' end.
#' @param panel The name of the panel.
#' @param group The template groups, or \code{NULL}.
#' @return A data frame with \code{Run}, \code{start} and \code{end} of the
#' binding region of every template, counted from 1.
#' @keywords internal
template_regions <- function(templates, relation, panel, group = NULL) {
    if (!is.null(group) && !"all" %in% group) {
        templates <- templates[templates$Group %in% group, ]
    }
    width <- nchar(as.character(templates$Sequence))
    from <- as.numeric(templates[[paste0("Allowed_Start_", relation)]])
    to <- as.numeric(templates[[paste0("Allowed_End_", relation)]])
    if (relation == "rev") {
        flipped <- c(width - to + 1, width - from + 1)
        from <- flipped[seq_along(width)]
        to <- flipped[length(width) + seq_along(width)]
    }
    keep <- !is.na(from) & !is.na(to)
    data.frame(Run = rep(panel, sum(keep)), start = from[keep], end = to[keep],
        stringsAsFactors = FALSE)
}

#' Pairing of Forward and Reverse Primers.
#'
#' Pairs forward and reverse primers such that coverage is maximized 
#' for every pair.
#'
#' @param primer.df An object of class \code{Primers}.
#' @return An object of class \code{Primers} containing the paired primers.
#' @keywords internal
pair_primers <- function(primer.df, template.df) {
    fw.idx <- which(primer.df$Forward != "")
    rev.idx <- which(primer.df$Reverse != "")
    if (length(fw.idx) == 0 || length(rev.idx) == 0) {
        return(primer.df) # nothing to pair
    }
    if (!"primer_coverage" %in% colnames(primer.df)) {
        stop("pair_primers requires primer coverage.")
    }
    # store already paired primers in 'both.df' for later output
    both.df <- primer.df[primer.df$Direction == "both",]
    if (nrow(both.df) > 0 && !"Covered_Seqs" %in% colnames(both.df)) {
        # the pairs carry the templates they cover as text (see below)
        both.df$Covered_Seqs <- vapply(
            covered_indices(both.df, template.df), function(x) {
                paste(template.df$Identifier[x], collapse = ",")
            }, character(1))
    }
    # try to pair all single forward/reverse primers
    fw.s.idx <- which(primer.df$Direction == "fw")
    rev.s.idx <- which(primer.df$Direction == "rev")
    # combinations of fw and rev primers
    combis <- expand.grid(fw.s.idx, rev.s.idx)
    if (nrow(combis) != 0) {
        # determine intersection between all combinations
        cvd <- covered_indices(primer.df, template.df)
        cvd.shared <- lapply(seq_len(nrow(combis)), 
            function(x) intersect(cvd[[combis[x,1]]], cvd[[combis[x,2]]])
        )
        cvg.shared <- vapply(cvd.shared, length, integer(1))
        combis$Coverage <- cvg.shared
        # exclude pairs that don't share any coverage
        sel.combis <- which(combis$Coverage != 0)
        combis <- combis[sel.combis,]
        # construct a new primer data frame using the pairs
        pair.df <- primer.df[combis[,1],]
        pair.df$Reverse <- primer.df$Reverse[combis[,2]]
        pair.df$primer_coverage <- combis$Coverage
        pair.df$Coverage_Ratio <- pair.df$primer_coverage / nrow(template.df)
        pair.df$Covered_Seqs <- unlist(lapply(cvd.shared[sel.combis], function(x) paste(template.df$Identifier[x], collapse = ",")))
        pair.df$Direction <- rep("both", nrow(combis))
        pair.df$ID <- factor(paste0(abbreviate(primer.df$ID[combis[,1]], 5), "+", abbreviate(primer.df$ID[combis[,2]], 5)))
        # select non-redundant pairs of primers:
        cvg.matrix <- get_coverage_matrix(pair.df, template.df)
        sel.cols <- remove_redundant_cols(seq_len(nrow(pair.df)), cvg.matrix)
        pair.df <- pair.df[sel.cols,]
    } else {
        pair.df <- NULL
    }
    # output the already paired primers as well as the new pairs
    out.df <- my_rbind(both.df, pair.df)
    ################
    # when pairing, we exclude primers that weren't paired such that only paired primers remained. otherwise we have problems with the subset coverage!!
    # check whether some primers couldn't be paired
    #missing.idx <- which(unlist(lapply(seq_len(nrow(primer.df)), function(x) all(!grepl(primer.df$ID[x], out.df$ID)))))
    #out.df <- my_rbind(primer.df[missing.idx, ], out.df)
    #################
    return(out.df)
}

# what was given in place of the object that a function takes
class_hint <- function(x) {
    if (is(x, "Primers")) {
        "This is a set of primers."
    } else if (is(x, "Templates")) {
        "This is a set of templates."
    } else if (inherits(x, "DesignResult")) {
        "This is the result of a design, which has no primers."
    } else if (is.list(x) && is(x[["opti"]], "Primers")) {
        "This is a list with the primers in $opti."
    } else {
        paste0("This is an object of class '", class(x)[1], "'.")
    }
}

# the format of a file to write: as given, or else from the file name
output_format <- function(fname, ftype) {
    if (is.null(ftype)) {
        is.csv <- grepl("\\.csv$", fname, ignore.case = TRUE)
        return(if (is.csv) "CSV" else "FASTA")
    }
    if (length(ftype) == 0 || !is.character(ftype)) {
        stop("'ftype' must be \"FASTA\" or \"CSV\".", call. = FALSE)
    }
    match.arg(toupper(ftype)[1], c("FASTA", "CSV"))
}

#' @rdname Output
#' @name Output
#' @aliases write_primers
#' @param variants Whether to write every unambiguous variant of a degenerate
#' primer on its own (FASTA files only), for example to order them separately.
#' The variants of a primer are labelled with the identifier of the primer and
#' a running number. By default, primers are written with their IUPAC codes.
#' @param compact Whether to write a table for ordering, as a CSV file: one row
#' per oligo with its name, the sequence from 5' to 3' in upper case, the
#' direction, the length, the melting temperature in degrees Celsius (when the
#' primers are evaluated) and the number of variants. Degenerate primers keep
#' their IUPAC codes, or get one row per variant with \code{variants = TRUE}.
#' With 5' tails in the settings, the sequence and the length are those of the
#' whole oligo, the binding part has a column of its own and the melting
#' temperature, that of the binding part, is named
#' \code{Melting_Temperature_Binding}. FASTA and the other CSV files hold the
#' binding parts, so that they read back as they are.
#' @param settings For primers that have not been evaluated: the settings whose
#' 5' tails the oligos of a compact table get. A design result and an evaluated
#' set carry their settings.
#' @return \code{write_primers} stores primers to disk. A forward and a reverse
#' primer of the same row are labelled with the identifier and the suffix
#' \code{_fw} or \code{_rev} if the identifier does not already end in it.
#' @export
#' @examples
#' 
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' # Store primers as FASTA
#' fname.fasta <- tempfile("my_primers", fileext = ".fasta")
#' write_primers(primer.df, fname.fasta)
#' # Store every variant of the degenerate primers
#' write_primers(primer.df, fname.fasta, variants = TRUE)
#' # Store primers as CSV
#' fname.csv <- tempfile("my_primers", fileext = ".csv")
#' write_primers(primer.df, fname.csv)
#' # A compact table for ordering
#' write_primers(primer.df, fname.csv, compact = TRUE)
write_primers <- function(primer.df, fname, ftype = NULL,
                          variants = FALSE, compact = FALSE,
                          settings = NULL) {
    if (inherits(primer.df, "DesignResult")) {
        if (is.null(settings)) {
            settings <- primer.df$settings
        }
        primer.df <- unpack_design(primer.df)$primers
    }
    if (!is(primer.df, "Primers")) {
        stop("Please supply a 'Primers' object. ", class_hint(primer.df),
            call. = FALSE)
    }
    # the tails are in the settings: those given, or those of the evaluation
    if (is.null(settings)) {
        settings <- evaluation_state(primer.df)$settings
    } else {
        settings <- use_settings(settings)
    }
    tails <- if (is.null(settings)) no_tails else primer_tails(settings)
    # primers may have been entered with their tail: the columns hold the rest
    if (has_tails(tails)) {
        primer.df <- strip_tails(primer.df, tails)$primers
    }
    if (isTRUE(compact)) {
        if (is.null(settings)) {
            say("The primers were not evaluated and no 'settings' were given: ",
                "the table holds them without 5' tails.")
        }
        if (!is.null(ftype) && toupper(ftype[1]) != "CSV") {
            stop("A compact table is written as CSV: leave out 'ftype' or set ",
                "ftype = \"CSV\".", call. = FALSE)
        }
        table <- order_table(primer.df, variants, tails)
        utils::write.csv(table, file = fname, row.names = FALSE)
        if ("Pools" %in% names(table)) {
            tubes <- sub("(\\.[^./\\\\]*)?$", "_tubes.csv", fname)
            utils::write.csv(tube_table(table), file = tubes,
                row.names = FALSE)
            say("Each oligo is listed once, with its pools. What goes into ",
                "the tube of each pool: ", tubes, ".")
        }
        if (has_tails(tails)) {
            say("The oligos have their 5' tails: ", tail_text(tails), ".")
        }
        return(invisible(fname))
    }
    if (has_tails(tails)) {
        say("The file holds the binding parts, without the 5' tails: ",
            "write_primers(compact = TRUE) gives the whole oligos.")
    }
    ftype <- output_format(fname, ftype)
    if (ftype == "FASTA") {
        has <- function(x) !is.na(x) & x != ""
        fw.idx <- which(has(primer.df$Forward))
        rev.idx <- which(has(primer.df$Reverse))
        ids <- as.character(primer.df$ID)
        both <- intersect(fw.idx, rev.idx)
        suffixed <- function(idx, suffix) {
            add <- idx %in% both & !endsWith(ids[idx], suffix)
            paste0(ids[idx], ifelse(add, suffix, ""))
        }
        seqs <- c(as.character(primer.df$Forward[fw.idx]),
            as.character(primer.df$Reverse[rev.idx]))
        labels <- c(suffixed(fw.idx, "_fw"), suffixed(rev.idx, "_rev"))
        if (isTRUE(variants)) {
            expanded <- lapply(seqs, expand_iupac)
            counts <- lengths(expanded)
            labels <- unlist(lapply(seq_along(labels), function(x) {
                if (counts[x] == 1) {
                    labels[x]
                } else {
                    paste0(labels[x], "_", seq_len(counts[x]))
                }
            }))
            seqs <- unlist(expanded)
        }
        write_fasta(seqs, labels, fname)
        if (has_partners(primer.df)) {
            say("A FASTA file does not keep which primers are partners: ",
                "write a CSV file, or read the partners with ",
                "read_primers(partner = TRUE).")
        }
    } else if (ftype == "CSV") {
        if (isTRUE(variants)) {
            warning("'variants' applies to FASTA files only.", call. = FALSE)
        }
        write.csv(primer.df, file = fname, row.names = FALSE)
    }
}
#' Table of Primers for Ordering
#'
#' @param primer.df A \code{Primers} object.
#' @param variants Whether to give every variant of a degenerate primer a row.
#' @param tails The 5' tails of the two directions, \code{""} for none.
#' @return A data frame with one row per oligo (ticket E11-12).
#' @keywords internal
order_table <- function(primer.df, variants = FALSE, tails = no_tails) {
    has <- function(x) !is.na(x) & x != ""
    ids <- as.character(primer.df$ID)
    # the melting temperature: from the table, else from the evaluation
    melting <- primer.df[["melting_temp"]]
    state <- evaluation_state(primer.df)
    if (is.null(melting) && !is.null(state)) {
        melting <- state$primers[["melting_temp"]][match(ids,
            as.character(state$primers$ID))]
    }
    if (is.null(melting)) {
        melting <- rep(NA_real_, nrow(primer.df))
    }
    pools <- current_pools(primer.df)
    pools_of <- function(id) {
        vapply(id, function(x) {
            paste(pools$primers$pool[pools$primers$primer == x],
                collapse = ", ")
        }, character(1), USE.NAMES = FALSE)
    }
    part <- function(direction) {
        column <- if (direction == "fw") "Forward" else "Reverse"
        idx <- which(has(primer.df[[column]]))
        both <- has(primer.df$Forward[idx]) & has(primer.df$Reverse[idx])
        tag <- paste0("_", direction)
        name <- paste0(ids[idx], ifelse(both & !endsWith(ids[idx], tag), tag, ""))
        data.frame(Name = name, Sequence = toupper(primer.df[[column]][idx]),
            Direction = rep(direction, length(idx)),
            Melting_Temperature = round(melting[idx], 1),
            Partner = ifelse(is_partner(primer.df)[idx], "yes", ""),
            Pools = pools_of(ids[idx]),
            stringsAsFactors = FALSE)
    }
    table <- rbind(part("fw"), part("rev"))
    table$Variants <- sequence_degeneracies(table$Sequence)
    if (isTRUE(variants) && nrow(table) > 0) {
        expanded <- lapply(table$Sequence, expand_iupac)
        counts <- lengths(expanded)
        table <- table[rep(seq_len(nrow(table)), counts), , drop = FALSE]
        label <- unlist(lapply(seq_along(counts), function(x) {
            if (counts[x] == 1) "" else paste0("_", seq_len(counts[x]))
        }))
        table$Name <- paste0(table$Name, label)
        table$Sequence <- toupper(unlist(expanded))
        table$Variants <- 1
    }
    # the ordered oligo: the tail of the direction and the binding part
    if (has_tails(tails)) {
        table$Binding_Sequence <- table$Sequence
        table$Sequence <- paste0(unname(tails[table$Direction]),
            table$Sequence)
        names(table)[names(table) == "Melting_Temperature"] <-
            "Melting_Temperature_Binding"
    }
    table$Length <- nchar(table$Sequence)
    wanted <- c("Name", "Sequence", "Binding_Sequence", "Direction", "Length",
        "Melting_Temperature", "Melting_Temperature_Binding", "Variants",
        if (has_partners(primer.df)) "Partner", if (!is.null(pools)) "Pools")
    table <- table[, intersect(wanted, names(table)), drop = FALSE]
    rownames(table) <- NULL
    table
}

# what goes into the tube of each pool, from an order table with `Pools`
tube_table <- function(table) {
    pools <- strsplit(table$Pools, ", ", fixed = TRUE)
    row <- rep(seq_len(nrow(table)), lengths(pools))
    out <- data.frame(Pool = unlist(pools), Name = table$Name[row],
        Sequence = table$Sequence[row], stringsAsFactors = FALSE)
    out <- out[order(as_number(out$Pool), out$Pool), , drop = FALSE]
    rownames(out) <- NULL
    out
}

#' Direction of Primers.
#'
#' Identifies the directionality of the input primers.
#'
#' @param primers A primer data frame.
#' @return \code{both} if both, forward and reverse primers exist in \code{primers}.
#' Otherwise, if either only forward primers or reverse primers exist, returns \code{fw}
#' or \code{rev}, respectively. Partner primers do not count.
#' @keywords internal
get_analysis_mode <- function(primers) {
    if (length(primers) == 0) {
        return(NULL)
    }
    partner <- is_partner(primers)
    # of partners only (a filtered set), the direction is theirs
    if (any(partner) && !all(partner)) {
        primers <- list(Forward = primers$Forward[!partner],
            Reverse = primers$Reverse[!partner])
        return(sequence_mode(as.data.frame(primers)))
    }
    return(sequence_mode(primers))
}

#' @rdname AnalysisStats
#' @name AnalysisStats
#' @aliases get_cvg_ratio
#' @details
#' The manner in which \code{get_cvg_ratio} determines the coverage ratio 
#' depends on the directionality of the input primers.
#' If either only forward or reverse primers are inputted, the individual
#' coverage of each primer is used to determine the overall coverage. 
#' If, however, forward and reverse primers are inputted at the same time, 
#' the coverage is defined by the intersection of binding events from both,
#' forward and reverse primers.
#'
#' @return By default, \code{get_cvg_ratio} returns a numeric providing 
#' the expected primer coverage ratio.
#' If \code{as.char} is \code{TRUE}, the output is provided as a
#' percentage-formatted character vector. 
#' The attributes \code{no_covered}, \code{no_templates}, 
#' and \code{covered_templates} provide the number of covered templates, 
#' the total number of templates, and the IDs of covered templates, respectively.
#' @export
#' @examples
#' 
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.df <- check_constraints(primer.df, template.df, settings)
#' # Determine the overall coverage
#' cvg.ratio <- get_cvg_ratio(primer.df, template.df)
#' # Determine the identitity coverage ratio 
#' cvg.ratio.0 <- get_cvg_ratio(primer.df, template.df, allowed.mismatches = 0)
get_cvg_ratio <- function(primer.df, template.df, allowed.mismatches = NULL, 
                        cvg.definition = c("constrained", "basic"), 
                        mode.directionality = NULL, as.char = FALSE) {
    if (length(primer.df) == 0 || nrow(primer.df) == 0) {
        # no coverage if there's no input.
        return(0.0)
    }
    if (!is(primer.df, "Primers")) {
        stop("Please input a primer data frame.")
    }
    if (!is(template.df, "Templates")) {
        stop("Please provide a valid template data frame.")
    }
    if (all(is_partner(primer.df))) {
        return(0.0) # a partner covers nothing
    }
    primer.df <- without_partners(primer.df)
    if (!has_coverage(primer.df) || length(template.df) == 0) {
        return(NA)
    }
    cvg.definition <- coverage_definition(cvg.definition)
    # check whether primers and templates correspond to one another
    if (!check_correspondence(primer.df, template.df)) {
        msg <- paste0("Could not match all coverage events to the input template data frame.\n",
            "Please verify whether the primer coverage was actually computed for the input template data frame.")
        stop(msg)
    }
    if (length(mode.directionality) == 0) {
        # determine directionality
        mode.directionality <- get_analysis_mode(primer.df)
    } else {
        # check input mode
        if (!mode.directionality %in% c("fw", "rev", "both")) {
            stop("Unknown mode directionality for cvg_ratio")
        }
    }
    if (cvg.definition == "constrained" && length(allowed.mismatches) == 0) {
        # use the vanilla coverage definition: faster and doesn't require mismatch information
        cvd <- get_covered_vanilla(primer.df, template.df, mode.directionality)
    } else {
        cvg.data <- get_template_cvg_data(primer.df, template.df)
        # select only coverage events from the selected cvg definition
        cvg.data <- cvg.data[cvg.data$Status == cvg.definition, ]
        # retrieve only the allowed coverage events
        if (length(allowed.mismatches) != 0) {
            # select only events with less or equal the allowed number of mismatches
            cvg.data <- cvg.data[which(cvg.data$Number_of_mismatches <=
                allowed.mismatches), ]
        } 
        cvd <- unique(cvg.data$Template)
    }
    max.cvg <- length(cvd) / nrow(template.df)  # maximum theoretical coverage
    if (as.char) {
        max.cvg <- paste0(round(max.cvg *100, 2), "%")
    }
    # add number of templates covered and total number of templates as attributes
    attr(max.cvg, "no_covered") <- length(cvd)
    attr(max.cvg, "no_templates") <- nrow(template.df)
    attr(max.cvg, "covered_templates") <- as.character(cvd)
    return(max.cvg)
}

#' Determination of the Covered Sequences.
#'
#' Determines the covered template sequences given by \code{template.df} 
#' that are covered by the primers given by \code{primers}.
#'
#' The manner in which the coverage ratio is evaluated depends on 
#' the directionality of the input primers.
#' If either only forward or reverse primers are inputted, the individual
#' coverage of each primer is used to determine the overall coverage. If, however,
#' forward and reverse primers are inputted at the same time, 
#' the coverage is defined by the intersection of binding events from both,
#' forward and reverse primers.
#'
#' @param primers A \code{Primers} object containing the primers
#' for which the coverage should be evaluated.
#' @param template.df A \code{Templates} object containing
#' the template sequences corresponding to \code{primers}. 
#' @param mode.directionality If \code{mode.directionality} is provided,
#' the coverage of templates is computed for a specific direction of primers.
#' Either "fw" (forward coverage only), "rev" (reverse coverage only), or "both" for both directions. If \code{mode.directionality} is not provided
#' the direction is determined by the input primers.
#' @return The IDs of all covered templates.
#' @keywords internal
get_covered_vanilla <- function(primers, template.df, mode.directionality = NULL) {
    if (length(primers) == 0 || nrow(primers) == 0) {
        # no coverage if there's no input.
        return(0.0)
    }
    if (!is(primers, "Primers")) {
        stop("Please input a primer data frame.")
    }
    if (!is(template.df, "Templates")) {
        stop("Please provide a valid template data frame.")
    }
    if (!has_coverage(primers) || length(template.df) == 0) {
        return(NA)
    }
    # check whether primers and templates correspond to one another
    if (!check_correspondence(primers, template.df)) {
        msg <- paste0("Could not match all coverage events to the input template data frame.\n",
            "Please verify whether the primer coverage was actually computed for the input template data frame.")
        stop(msg)
    }
    fw.idx <- which(primers$Forward != "")
    rev.idx <- which(primers$Reverse != "")
    if (length(mode.directionality) == 0) {
        # determine directionality
        mode.directionality <- get_analysis_mode(primers)
    } else {
        # check input mode
        if (!mode.directionality %in% c("fw", "rev", "both")) {
            stop("Unknown mode directionality for cvg_ratio")
        }
    }
    primer.df <- primers
    if (mode.directionality == "both") {
        # fw and rev primers -> intersection of fw and rev cvg events gives the total
        # coverage
        hits.fw <- unique(unlist(covered_indices(primer.df[fw.idx, ], template.df)))
        hits.rev <- unique(unlist(covered_indices(primer.df[rev.idx, ], template.df)))
        cvd <- intersect(hits.fw, hits.rev)  # idx of covered templates
    } else if (mode.directionality == "fw") {
        # only fw primers direction
        cvd <- unique(unlist(covered_indices(primer.df[fw.idx, ], template.df)))
    } else {
        cvd <- unique(unlist(covered_indices(primer.df[rev.idx, ], template.df)))
    }
    # convert to template IDs
    cvd <- template.df$ID[cvd]
    return(cvd)
}
