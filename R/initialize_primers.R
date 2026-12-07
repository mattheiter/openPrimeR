############
# Initialization of Primers
############

#' Primer Length Check.
#'
#' Checks whether it is possible to construct primers of the desired length.
#'
#' @param template.df Template data frame.
#' @param allowed.region.definition Definition of allowed binding regions.
#' @param primer.lengths The desired lengths of the priemrs.
#' @param mode.directionality The primer directionality.
#' @return TRUE, if primers of the desired length can be constructed, 
#' @keywords internal
#' FALSE otherwise.
check.init.primer.length <- function(template.df, 
    allowed.region.definition = c("within", "any"), primer.lengths, 
    mode.directionality = c("fw", "rev", "both")) {

    if (length(allowed.region.definition) == 0) {
        stop("Please supply the 'allowed.region.definition' arg.")
    }
    allowed.region.definition <- match.arg(allowed.region.definition)
    if (length(mode.directionality) == 0) {
        stop("Please supply the 'mode.directionality' arg.")
    }
    mode.directionality <- match.arg(mode.directionality)
    if (length(template.df) == 0) {
        stop("No templates available.")
    }
    if (length(primer.lengths) == 0) {
        stop("No primer length specified.")
    }
    check <- NULL
    if (mode.directionality == "fw") {
        check <- check.init.primer.length.single(template.df$Allowed_fw, allowed.region.definition, 
            min(primer.lengths))
    } else if (mode.directionality == "rev") {
        check <- check.init.primer.length.single(template.df$Allowed_rev, allowed.region.definition, 
            min(primer.lengths))
    } else {
        check.fw <- check.init.primer.length.single(template.df$Allowed_fw, allowed.region.definition, 
            min(primer.lengths))
        check.rev <- check.init.primer.length.single(template.df$Allowed_rev, allowed.region.definition, 
            min(primer.lengths))
        check <- check.fw && check.rev
    }
    return(check)
}
#' Primer Length Check.
#'
#' Checks whether it is possible to construct primers of the desired length.
#'
#' @param allowed String containing the allowed binding sequence.
#' @param allowed.region.definition Definition of allowed binding regions.
#' @param min.len Minimal desired primer lengths.
#' @return TRUE if primers of the desired length can be constructed,
#' FALSE otherwise.
#' @keywords internal
check.init.primer.length.single <- function(allowed, 
    allowed.region.definition = c("within", "any"), min.len) {
    # allowed: allowed binding region min.len: minimal primer length required by user
    if (length(allowed.region.definition) == 0) {
        stop("Please supply the 'allowed.region.definition' arg.")
    }
    allowed.region.definition <- match.arg(allowed.region.definition)
    if (allowed.region.definition == "within" && any(nchar(allowed) < min.len)) {
        warning("Selected region is too short to create primers for all templates.")
        return(FALSE)
    } else {
        return(TRUE)
    }
}
#' Creation of an Initial Primer Set.
#'
#' Creates an initial set of candidate primers for primer design.
#'
#' @param template.df Template data frame.
#' @param primer.lengths Vector containing the permissible primer lengths.
#' @param mode.directionality Direction of primers to be created.
#' @param sample Name of the template sample.
#' @param allowed.region.definition Definition of the allowed binding region.
#' @param init.algo Algorithm for initializing primers.
#' @param max.degen Maximal allowed degeneration of created primers.
#' @param conservation Required conservation of primers.
#' The value of \code{conservation} should be in the range[0,1].
#' @param updateProgress Shiny progress object.
#' @param cluster.mismatches Mismatches within which windows are merged into
#' degenerate candidates; \code{-1} creates plain windows only.
#' @return An initialized data frame of candidate primers.
#' @keywords internal
create.initial.primer.set <- function(template.df, primer.lengths, mode.directionality = c("fw", "rev"), 
    sample, allowed.region.definition = c("within", "any"), 
    init.algo = c("naive", "tree"), max.degen, conservation, updateProgress = NULL,
    cluster.mismatches = 2) {

    if (length(init.algo) == 0) {
        stop("Please supply the 'init.algo' arg.")
    }
	init.algo <- match.arg(init.algo)
    if (length(mode.directionality) == 0) {
        stop("Please supply the 'mode.directionality' arg.")
    }
	mode.directionality <- match.arg(mode.directionality)
    if (length(allowed.region.definition) == 0) {
        stop("Please supply the 'allowed.region.definition' arg.")
    }
    allowed.region.definition <- match.arg(allowed.region.definition)
    seqs <- template.df$Sequence
    if (mode.directionality == "fw") {
        # Set the positions in the sense sequence
        l.s <- template.df$Allowed_Start_fw
        e.s <- template.df$Allowed_End_fw
    } else if (mode.directionality == "rev") {
        # Start primer design start/end in reverse complement sequence
        l.s <- nchar(template.df$Sequence) - template.df$Allowed_End_rev + 1 # smaller number (e.g. 1)
        e.s <- nchar(template.df$Sequence) - template.df$Allowed_Start_rev + 1 # larger number (e.g. 30)
        # in R, base by base, this takes seconds for genomes
        seqs <- tolower(core_reverse_complement(seqs))
    }
    # if l.s/e.s is NA -> create primers for the full sequence
    l.s[is.na(l.s)] <- 1
    e.s[is.na(e.s)] <- nchar(seqs)[is.na(e.s)]
    # ensure that required primer lengths can be fulfilled
    if (allowed.region.definition == "within") {
        if (any(max(primer.lengths) > (e.s - l.s + 1))) {
            warning("The specified maximal primer length ('", max(primer.lengths),
                    "') exceeds the length of the shortest target binding region ('", min(e.s - l.s +1), "').")
            # select only feasible primer lengths
            sel <- which(primer.lengths <= min(e.s - l.s + 1))
            primer.lengths <- primer.lengths[sel]
        }
    } else {
        # any intersection with binding range: primer length may not exceed the sequence length
        end <- NULL
        if (mode.directionality == "fw") {
            end <- max(template.df$Allowed_Start_fw)
        } else {
            end <- max(template.df$Allowed_End_rev - nchar(template.df$Sequence)) + 1
        }
        if (any(max(primer.lengths) > (nchar(template.df$Sequence) - end + 1))) {
            warning("Specified maximal primer length ('", max(primer.lengths), "') exceeded the length of at least one sequence ('", min(nchar(template.df$Sequence)), "').")
            sel <- which(primer.lengths <= min(nchar(template.df$Sequence) - end + 1))
            primer.lengths <- primer.lengths[sel]

        }
    }
    if (length(primer.lengths) == 0) {
        return(NULL)
    }
    if (init.algo == "tree") {
        message("init.algo = 'tree' is no longer a separate mode: ",
            "primers are created by the single workflow of the 'naive' ",
            "algorithm, which also merges similar windows into degenerate ",
            "primers. MAFFT is not used.")
    }
    # change group IDs to be unique
    group.tags <- unique_tags(unique(template.df$Group), 3)
    seq.groups <- group.tags[match(template.df$Group, unique(template.df$Group))]
    seq.IDs <- unique_tags(template.df$ID, 5)
    candidates <- initial_candidates(template.df, mode.directionality,
        range(primer.lengths), allowed.region.definition, max.degen,
        cluster.mismatches)
    if (is.function(updateProgress)) {
        updateProgress(1/2, mode.directionality, "inc")
    }
    if (nrow(candidates) == 0) {
        return(NULL)
    }
    # use group identifiers for primers if there are several groups, else
    # the identifier of the template of the first occurrence
    use.ids <- seq.IDs[candidates$Template]
    if (length(unique(seq.groups)) > 1) {
        use.ids <- seq.groups[candidates$Template]
    }
    short <- vapply(unique(use.ids), function(id) abbreviate(id, 5), "")
    short <- short[match(use.ids, unique(use.ids))]
    ends <- candidates$Position + nchar(candidates$Sequence) - 1
    # windows keep the case of their template, as in version 1; a merged
    # candidate follows the case of the template of its leading window
    primers <- substring(seqs[candidates$Template], candidates$Position, ends)
    merged <- which(candidates$Kind == "merged")
    leading <- primers[merged]
    lower <- leading == tolower(leading) & leading != toupper(leading)
    primers[merged] <- ifelse(lower, tolower(candidates$Sequence[merged]),
        candidates$Sequence[merged])
    # a merged candidate sits at the origin of its leading window: it gets the
    # next number there, so that identifiers stay unique
    number <- occurrence_number(candidates$Template, candidates$Position, ends)
    names(primers) <- paste0(candidates$Template, "-", number, "|", short, "|",
        candidates$Position, ":", ends, "|_", mode.directionality)
    return(primers)
}
#' Primer Identifier Creation.
#' 
#' Creates identifiers for generated primers.
#'
#' @param sample Sample name of the templates.
#' @param seq.IDs Identifiers of the templates.
#' @param seq.identifiers The index of the seq.
#' @param all.starts Primer positions (start).
#' @param all.ends Primer positions (end).
#' @param identifier Direction keyword.
#' @param seq.primers The primer sequences as strings.
#' @return Identifiers for each primer.
#' @keywords internal
get.primer.identifier.string <- function(sample, seq.IDs, seq.identifier, all.starts, all.ends,
                                    identifier, seq.primers) {
    enum <- seq_along(seq.IDs)
    seq.names.short <- paste(paste0(seq.identifier, "-", enum), "|", seq.IDs, "|", 
                        all.starts, ":", all.ends, "|_",
                        identifier, sep = "")
    return(seq.names.short)
}
#' @rdname PrimerDesign
#' @name PrimerDesign
#' @aliases get_initial_primers
#' @return \code{get_initial_primers} returns a data frame 
#' with candidate primers for optimization.
#' @export 
#' @examples
#' 
#' data(Ippolito)
#' # Naive primer initialization
#' init.primers <- get_initial_primers("InitialPrimers", template.df, 
#'                          c(18,18), "fw", init.algo = "naive")
#' # Tree-based primer initialization (requires MAFFT)
#' \dontrun{
#' init.primers <- get_initial_primers("InitialPrimers", template.df, 
#'                          c(18,18), "fw", init.algo = "tree")
#' }
get_initial_primers <- function(sample, template.df, primer.lengths, 
    mode.directionality = c("fw", "rev"), allowed.region.definition = c("within", "any"), 
    init.algo = c("naive", "tree"), max.degen = 16, conservation = 1.0, updateProgress = NULL,
    cluster.mismatches = 2) {

    if (length(init.algo) == 0) {
        stop("Please supply the 'init.algo' arg.")
    }
	init.algo <- match.arg(init.algo)
    if (length(mode.directionality) == 0) {
        stop("Please supply the 'mode.directionality' arg.")
    }
	mode.directionality <- match.arg(mode.directionality)
    if (length(allowed.region.definition) == 0) {
        stop("Please supply the 'allowed.region.definition' arg.")
    }
    allowed.region.definition <- match.arg(allowed.region.definition)
    if (length(primer.lengths) != 2) {
        stop("Primer lengths should be an interval")
    }
    if (primer.lengths[2] < primer.lengths[1]) {
        stop("Primer length doesn't specify an interval")
    }
    if (conservation < 0 || conservation > 1) {
        stop("The conservation percentile should be in the range [0,1]")
    }
    primer.lengths <- primer.lengths[1]:primer.lengths[2]
    if (any(primer.lengths <= 0)) {
        stop("All primer lengths have to be strictly positive.")
    }
    if (max.degen <= 0) {
        stop("The maximal primer degeneracy has to be strictly positive.")
    }
    if (is.function(updateProgress)) {
        detail <- "Creating primers"
        updateProgress(1/2, detail, "inc")
    }
    if (length(cluster.mismatches) != 1 || is.na(cluster.mismatches) ||
        cluster.mismatches < -1 || cluster.mismatches > 4) {
        stop("'cluster.mismatches' has to be -1 (no merging) or between 0 and 4.")
    }
    primer.set <- create.initial.primer.set(template.df, primer.lengths, mode.directionality, 
        sample, allowed.region.definition, init.algo, max.degen, conservation, updateProgress,
        cluster.mismatches)
    if (is.function(updateProgress)) {
        detail <- "Structuring"
        updateProgress(1/2, detail, "inc")
    }
    candidate_table(primer.set, match.arg(mode.directionality, c("fw", "rev")),
        sample)
}

# A short tag for each name: of its substrings of length k, the one that the
# fewest names have, then the first in sort order. The same tags as
# uniqtag::uniqtag(xs, k), whose search per name takes seconds for thousands of
# templates.
unique_tags <- function(xs, k) {
    xs <- as.character(xs)
    if (length(xs) == 0) {
        return(stats::setNames(character(0), character(0)))
    }
    size <- nchar(xs)
    count <- pmax(size - k + 1L, 1L)
    owner <- rep.int(seq_along(xs), count)
    start <- sequence(count)
    kmer <- substr(xs[owner], start, start + k - 1L)
    kmers <- sort(unique(kmer))
    id <- match(kmer, kmers)
    once <- !duplicated(owner * (length(kmers) + 1) + id)
    shared <- tabulate(id[once], length(kmers))
    best <- order(owner, shared[id], id, method = "radix")
    tags <- kmers[id[best[!duplicated(owner[best])]]]
    uniqtag::make_unique_all_or_none(stats::setNames(tags, xs), "-")
}

# For each element, how many up to and including it have the same three values.
occurrence_number <- function(first, second, third) {
    n <- length(first)
    if (n == 0) {
        return(integer(0))
    }
    sorted <- order(first, second, third, method = "radix")
    differs <- function(x) diff(x[sorted]) != 0
    starts <- c(TRUE, differs(first) | differs(second) | differs(third))
    position <- seq_len(n)
    number <- integer(n)
    number[sorted] <- position - cummax(position * starts) + 1L
    number
}

# The Primers object of the candidates of one direction, named by their unique
# identifiers. read_primers.internal gives the same for such names, but parses
# them to find the directions, which takes seconds for large candidate sets.
candidate_table <- function(primers, direction, sample.name) {
    if (length(primers) == 0) {
        return(NULL)
    }
    ids <- sub(">", "", names(primers), fixed = TRUE)
    sequences <- unname(primers)
    none <- rep("", length(sequences))
    forward <- if (direction == "fw") sequences else none
    reverse <- if (direction == "rev") sequences else none
    identifiers <- paste0(seq_along(sequences), direction)
    degeneracy <- sequence_degeneracies(sequences)
    # an empty sequence has the degeneracy 1
    one <- rep(1, length(sequences))
    table <- data.frame(Identifier = identifiers, ID = ids, Forward = forward,
        Reverse = reverse, primer_length_fw = nchar(forward),
        primer_length_rev = nchar(reverse), Direction = direction,
        Degeneracy_fw = if (direction == "fw") degeneracy else one,
        Degeneracy_rev = if (direction == "rev") degeneracy else one,
        Run = sample.name,
        stringsAsFactors = FALSE)
    table$ID <- factor(table$ID, levels = table$ID)
    table$Identifier <- factor(table$Identifier, levels = table$Identifier)
    Primers(table)
}
#' Creation of Initial Primers
#' 
#' Creates a set of candidate primers.
#'
#' @param template.df Template data frame.
#' @param sample.name Name of the template sample.
#' @param primer.lengths Interval of minimal and maximal desired primer length.
#' @param mode.directionality Direction of primers to be created.
#' @param init.algo Algorithm for initializing primers.
#' @param allowed.region.definition Definition of the allowed binding region.
#' @param max.degen Maximal allowed degeneration of created primers.
#' @param conservation Required conservation of primers.
#' The value of \code{conservation} should be in the range[0,1].
#' @param cur.results.loc Location for writing the primers as csv.
#' @return An initial primer data frame.
#' @keywords internal
initialize.primer.set <- function(template.df, sample.name, primer.lengths, allowed.region.definition, 
    mode.directionality, init.algo, max.degen, conservation, cur.results.loc) {
    out.name <- get.init.file.name(cur.results.loc, sample.name, primer.lengths, 
        mode.directionality, allowed.region.definition, init.algo, max.degen, conservation)


    primer.df <- get_initial_primers(sample.name, template.df, primer.lengths, mode.directionality, 
        allowed.region.definition, init.algo, max.degen, conservation)
    if (length(out.name) != 0) {
        dir.create(dirname(out.name), showWarnings = FALSE, recursive = TRUE)
        write.csv(primer.df, file = out.name, row.names = FALSE)
    }
    return(primer.df)
}
