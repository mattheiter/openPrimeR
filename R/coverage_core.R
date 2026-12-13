# Basic coverage through the native core: where each primer binds each template,
# and the columns of the Primers objects that describe it.

#' Binding Sites of Primers of One Direction
#'
#' Searches primers on templates with at most a number of mismatches and without
#' insertions or deletions. For each primer and template, the site with the
#' fewest mismatches in the allowed region is reported, and the one outside it;
#' of equally good sites the first in the direction of the primer.
#'
#' @param primers Primer sequences, 5' to 3'.
#' @param templates Template sequences of the forward strand.
#' @param allowed.start,allowed.end First and last allowed position of each
#' template, counted from 1 on the forward strand.
#' @param direction \code{fw} primers bind the forward strand, \code{rev}
#' primers its reverse complement.
#' @param allowed.mismatches Number of mismatches up to which a primer binds.
#' @param allowed.region.definition Whether the whole primer has to lie in the
#' allowed region (\code{within}) or only a part of it (\code{any}).
#' @param max.sites The largest number of sites to report.
#' @param format.positions Whether to also write the mismatched positions of
#' each site as \code{(3,17)}, in a column \code{positions} of the sites.
#' @param coding \code{NULL}, or the coding of the templates as of
#' \code{\link{template_coding}}: a mismatched site in the allowed region then
#' only counts if it keeps the amino acids.
#' @param gate The free energy gate of \code{\link{gate_state}}: a site counts
#' only if its free energy at the temperature of the gate is at most the cutoff
#' of the primer, and its last base matches. No gate if the cutoff is
#' \code{NA}.
#'
#' @return A list with a data frame \code{sites} (primer and template indices,
#' \code{start} and \code{end} on the forward strand, \code{in_region} and
#' \code{mismatches}) ordered by primer, template and region, and
#' \code{mismatch_position}, the mismatched primer positions of all sites in
#' the order of the sites.
#' @keywords internal
core_binding_sites <- function(primers, templates, allowed.start, allowed.end,
    direction = c("fw", "rev"), allowed.mismatches,
    allowed.region.definition = c("within", "any"), max.sites = 5e7,
    format.positions = FALSE, coding = NULL, gate = gate_state()) {
    direction <- match.arg(direction)
    allowed.region.definition <- match.arg(allowed.region.definition)
    templates <- core_sequences(templates, "template")
    width <- nchar(templates)
    # positions [begin, end), counted from 0 on the strand that is searched
    begin <- as.integer(allowed.start) - 1L
    end <- as.integer(allowed.end)
    if (direction == "rev") {
        mirrored <- width - end
        end <- width - begin
        begin <- mirrored
    }
    loop_limit <- as.integer(if (is.null(gate$max_loop)) 30L else gate$max_loop)
    found <- rcpp_binding_sites(core_sequences(primers, "primer"), templates,
        begin, end, allowed.region.definition,
        as.integer(allowed.mismatches), max.sites, core_threads(),
        direction == "rev", format.positions, as.integer(coding$state),
        as.integer(coding$begin), as.integer(coding$phase),
        gate$cutoff, loop_limit, gate$concentrations,
        if (is.null(gate$temperature)) 310.15 else gate$temperature,
        if (is.null(gate$per_variant)) 0 else gate$per_variant)
    length.of <- nchar(primers)[found$primer]
    start <- found$start
    if (direction == "rev") {
        start <- width[found$template] - start - length.of + 2L
    }
    sites <- data.frame(primer = found$primer, template = found$template,
        start = as.integer(start), end = as.integer(start + length.of - 1L),
        in_region = found$in_region, mismatches = found$mismatches)
    if (format.positions) {
        sites$positions <- found$positions
    }
    list(sites = sites, mismatch_position = found$mismatch_position)
}

#' Binding Sites of the Primers of One Direction in a Primer Data Frame
#'
#' @param primers Primer data frame.
#' @param template.df Template data frame.
#' @param direction \code{fw} or \code{rev}.
#' @param allowed.mismatches Number of mismatches up to which a primer binds.
#' @param allowed.region.definition \code{within} or \code{any}.
#' @param amino.acid.rule Whether a mismatched site in an expressed region
#' only counts if it keeps the amino acids. \code{FALSE} gives the counting of
#' version 1: every site up to the allowed mismatches counts.
#'
#' @return A data frame of sites as of \code{\link{core_binding_sites}}, with
#' \code{primer} the row in \code{primers} and a column \code{positions} that
#' writes the mismatched positions of each site as \code{(3,17)}.
#' @keywords internal
direction_binding_sites <- function(primers, template.df,
    direction = c("fw", "rev"), allowed.mismatches,
    allowed.region.definition, amino.acid.rule = TRUE) {
    direction <- match.arg(direction)
    column <- if (direction == "fw") "Forward" else "Reverse"
    sequences <- as.character(primers[[column]])
    used <- which(!is.na(sequences) & sequences != "")
    start.column <- paste0("Allowed_Start_", direction)
    end.column <- paste0("Allowed_End_", direction)
    # labels for error messages
    input <- stats::setNames(sequences[used], primers$ID[used])
    templates <- stats::setNames(as.character(template.df$Sequence),
        template.df$ID)
    coding <- NULL
    if (amino.acid.rule && allowed.mismatches > 0 && length(used) > 0) {
        coding <- template_coding(template.df, direction)
    }
    found <- core_binding_sites(input, templates,
        template.df[[start.column]], template.df[[end.column]], direction,
        allowed.mismatches, allowed.region.definition, format.positions = TRUE,
        coding = coding)
    sites <- found$sites
    sites$primer <- used[sites$primer]
    sites
}

#' Sites that Count for On-Target or Off-Target Coverage
#'
#' @param sites Sites of one direction, ordered by primer and template with the
#' site in the allowed region first.
#' @param direction \code{fw} or \code{rev}, the direction of the sites.
#' @param mode \code{on_target} or \code{off_target}.
#'
#' @return At most one site per primer and template.
#' @keywords internal
select_sites <- function(sites, direction = c("fw", "rev"),
    mode = c("on_target", "off_target")) {
    direction <- match.arg(direction)
    mode <- match.arg(mode)
    if (mode == "off_target") {
        return(sites[!sites$in_region, , drop = FALSE])
    }
    sites[sites$in_region, , drop = FALSE]
}

#' Binding Sites of Primer Pairs
#'
#' Of a primer with both a forward and a reverse sequence, only the sites on
#' templates that both bind are kept.
#'
#' @param fw,rev Sites of the two directions.
#' @param pairs Rows of the primers that have both sequences.
#'
#' @return A list with the remaining sites \code{fw} and \code{rev}.
#' @keywords internal
pair_sites <- function(fw, rev, pairs) {
    key <- function(sites) paste(sites$primer, sites$template)
    fw.key <- key(fw)
    rev.key <- key(rev)
    list(
        fw = fw[!fw$primer %in% pairs | fw.key %in% rev.key, , drop = FALSE],
        rev = rev[!rev$primer %in% pairs | rev.key %in% fw.key, , drop = FALSE]
    )
}

#' Columns that Describe the Binding of Primers
#'
#' @param fw,rev At most one site per primer and template, ordered by primer and
#' template.
#' @param primers Primer data frame.
#' @param template.df Template data frame.
#'
#' @return A data frame with one row per primer and the columns of basic
#' coverage, comma-separated where there is one value per covered template.
#' @keywords internal
basic_coverage_columns <- function(fw, rev, primers, template.df) {
    n <- nrow(primers)
    type <- as.character(primers$Direction)
    # a primer pair covers the templates that both of its sequences bind
    both <- type == "both"
    pairs <- pair_sites(fw, rev, which(both))
    fw <- pairs$fw[pairs$fw$primer %in% which(type != "rev"), , drop = FALSE]
    rev <- pairs$rev[pairs$rev$primer %in% which(type != "fw"), , drop = FALSE]

    # one string per primer from one value per site
    joined <- function(values, sites) {
        parts <- split(as.character(values),
            factor(sites$primer, levels = seq_len(n)))
        vapply(parts, paste, character(1), collapse = ",", USE.NAMES = FALSE)
    }
    # where a site lies relative to the allowed regions of its template
    from_fw <- function(position, sites) {
        position - as.integer(template.df$Allowed_End_fw)[sites$template] - 1L
    }
    from_rev <- function(position, sites) {
        start <- as.integer(template.df$Allowed_Start_rev)[sites$template]
        start - position - 1L
    }
    covering <- rbind(fw[, c("primer", "template")],
        rev[!both[rev$primer], c("primer", "template")])
    covering <- covering[order(covering$primer, covering$template), ]
    count <- tabulate(covering$primer, n)
    # of a pair, a template is in the allowed region if both sites are; fw and
    # rev rows of pairs follow the same templates in the same order
    allowed.fw <- joined(fw$in_region, fw)
    allowed.rev <- joined(rev$in_region, rev)
    allowed <- ifelse(type == "rev", allowed.rev, allowed.fw)
    pair.fw <- fw[both[fw$primer], , drop = FALSE]
    pair.rev <- rev[both[rev$primer], , drop = FALSE]
    allowed[both] <- joined(pair.fw$in_region & pair.rev$in_region,
        pair.fw)[both]

    data.frame(
        primer_coverage = count,
        Coverage_Ratio = count / nrow(template.df),
        Binding_Position_Start_fw = joined(fw$start, fw),
        Binding_Position_End_fw = joined(fw$end, fw),
        Binding_Position_Start_rev = joined(rev$start, rev),
        Binding_Position_End_rev = joined(rev$end, rev),
        Binding_Region_Allowed = allowed,
        Binding_Region_Allowed_fw = allowed.fw,
        Binding_Region_Allowed_rev = allowed.rev,
        Nbr_of_mismatches_fw = joined(fw$mismatches, fw),
        Nbr_of_mismatches_rev = joined(rev$mismatches, rev),
        Mismatch_pos_fw = joined(fw$positions, fw),
        Mismatch_pos_rev = joined(rev$positions, rev),
        Covered_Seqs = joined(template.df$Identifier[covering$template],
            covering),
        Relative_Forward_Binding_Position_Start_fw =
            joined(from_fw(fw$start, fw), fw),
        Relative_Forward_Binding_Position_End_fw =
            joined(from_fw(fw$end, fw), fw),
        Relative_Forward_Binding_Position_Start_rev =
            joined(from_fw(rev$start, rev), rev),
        Relative_Forward_Binding_Position_End_rev =
            joined(from_fw(rev$end, rev), rev),
        Relative_Reverse_Binding_Position_Start_fw =
            joined(from_rev(fw$start, fw), fw),
        Relative_Reverse_Binding_Position_End_fw =
            joined(from_rev(fw$end, fw), fw),
        Relative_Reverse_Binding_Position_Start_rev =
            joined(from_rev(rev$start, rev), rev),
        Relative_Reverse_Binding_Position_End_rev =
            joined(from_rev(rev$end, rev), rev),
        stringsAsFactors = FALSE
    )
}

# The free energy gate of the coverage (roadmap section 3.3). It is off unless a
# cutoff is set: the design switches it on for its own coverage and for the
# evaluation of its result. The PCR concentrations are those of the settings.
gate_env <- new.env(parent = emptyenv())
gate_env$state <- list(cutoff = NA_real_, concentrations = numeric(7),
    max_loop = 30L, temperature = 310.15, per_variant = 0)

#' The Free Energy Gate in Force
#'
#' @return A list with the \code{cutoff} in kcal/mol at the \code{temperature}
#' of the gate in K (\code{NA} for none), \code{per_variant} (see
#' \code{\link{gate_cutoff}}) and the PCR \code{concentrations}.
#' @keywords internal
gate_state <- function() {
    gate_env$state
}

#' Evaluate with a Free Energy Gate
#'
#' @param cutoff The cutoff in kcal/mol at the annealing temperature of the
#' settings.
#' @param settings A \code{DesignSettings} object, for the concentrations.
#' @param code The code to run with the gate.
#' @param max_loop The longest loop of a binding structure, in bases.
#' @return The value of \code{code}; the gate is restored afterwards.
#' @keywords internal
with_gate <- function(cutoff, settings, code, max_loop = 30L) {
    before <- gate_env$state
    on.exit(gate_env$state <- before)
    gate_env$state <- list(cutoff = as.numeric(cutoff),
        concentrations = pcr_concentrations(PCR(settings)),
        max_loop = max_loop,
        temperature = convert_temperature(gate_temperature(settings), "K"),
        per_variant = gate_per_variant(settings))
    force(code)
}
