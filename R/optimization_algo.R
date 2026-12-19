############
# Primer optimization algorithms
###########

#' Design a Multiplex Primer Set
#'
#' Designs a set of primers that covers the templates with as few primers as
#' possible. The design does not relax constraints: candidates beyond the limits
#' of the settings are rejected, and if the target cannot be reached, the best
#' set is returned with a report. The arguments init.algo, opti.algo,
#' conservation and cur.results.loc have no effect any more and give a notice if
#' given; they are kept so that scripts of version 1 run.
#'
#' @param template.df A \code{Templates} object containing the template
#' sequences with annotated primer target binding regions.
#' @param mode.directionality The template strand for which primers shall be
#' designed.
#' Primers can be designed either for forward strands ("fw"),
#' for reverse strands ("rev"), or for both strands ("both"). The default
#' setting
#' is "both".
#' @param settings A \code{DesignSettings} object specifying the constraint
#' settings for designing primers.
#' The path or the name of a settings file works too; without settings, the
#' stored configuration of \code{setup_wizard} or else the settings shipped with
#' the package are used, and a message says which.
#' @param init.algo The algorithm to be used for initializing primers.
#' There is one workflow, whatever the value: primers are the substrings of the
#' allowed binding regions of the
#' input template sequences, and degenerate primers (at most \code{max.degen}
#' variants) are merged from
#' similar substrings where that covers more templates. \code{"naive"} and
#' \code{"tree"} are accepted
#' for compatibility; \code{"tree"} gives a message and does not use MAFFT.
#' @param opti.algo Deprecated: only the greedy optimizer exists, which solves
#' the set cover problem. \code{"ILP"} also uses it.
#' @param required.cvg The desired ratio of of covered template sequences.
#' If the target coverage ratio cannot be reached, the best set that was found
#' is returned together with a report; no constraint is relaxed.
#' The default \code{required.cvg} is set to 1, indicating that 100\% of the
#' templates are to be covered.
#' @param timeout Seconds for the whole design. If the time is over once a set
#' is selected, the steps left (repairs, merging, checks) are skipped and the
#' set is returned with a warning; \code{report$timeout} names the skipped
#' steps. If there is no set yet, \code{design_primers} stops with an error.
#' It is checked between the steps and within the long computations of a step,
#' so a call can end somewhat later.
#' The default is \code{Inf}, which does not limit the runtime.
#' @param max.degen The maximal degeneracy of primer candidates, that is the
#' number of
#' variants of an ambiguous primer. The default setting is \code{16}, which
#' means
#' that at most 4 maximally degenerate positions are allowed per primer.
#' @param conservation Deprecated: it has no effect.
#' @param sample.name An identifier for the primer design task. The default
#' setting is
#' \code{NULL}, which means that the run identifier provided in
#' \code{template.df} is used.
#' @param cur.results.loc Deprecated: the design writes no files.
#' @param primer.df An optional \code{Primers} object. If an evaluated
#' \code{primer.df} is provided,
#' the primer design procedure only optimizes \code{primer.df} and does not
#' perform
#' the initialization and filtering steps. The default is \code{NULL} such that
#' primers are initialized and filtered from scratch.
#' @param updateProgress Deprecated: a progress callback of the Shiny frontend,
#' which is no longer maintained. \code{NULL} by default.
#' @rdname design_primers
#' @name design_primers
#' @aliases design_primers
#' @details
#' The primer design algorithm used by \code{design_primers} consists
#' of three steps: primer initialization, filtering, and optimization.
#' The candidates are the substrings of the allowed binding regions of all
#' input templates, and degenerate primers merged from similar substrings
#' (at most \code{max.degen} variants) where that covers more templates. There
#' is one workflow; \code{init.algo} is kept for compatibility.
#'
#' The candidate primer set is filtered according to the limits of the
#' constraints specified in the \code{settings} object, and the remaining
#' candidates are penalized by their distance from the desired values.
#' If you would like to skip the initialization and filtering stages,
#' you can provide an evaluated \code{Primers} object via \code{primer.df}.
#'
#' Optimizing a primer set entails finding the smallest subset of primers
#' maximizing the coverage, which is done by solving the set cover problem.
#' If melting temperature differences are a constraint,
#' the optimization procedure automatically samples ranges of melting
#' temperatures to find optimal sets for all possible temperatures.
#' You can select the used optimization algorithm via \code{opti.algo}, where
#' you can set "Greedy"; "ILP" is deprecated and also uses the greedy
#' algorithm, since the integer linear programs were removed.
#'
#' Every direction to design needs a binding region in the templates (see
#' \code{\link{assign_binding_regions}}); without one, \code{design_primers}
#' stops and shows the choices.
#'
#' If \code{settings} is omitted, the configuration stored by
#' \code{\link{setup_wizard}} is used, or else the settings shipped with the
#' package; a message says which. A stored maximal degeneracy applies when
#' \code{max.degen} is omitted.
#'
#' @param max.primers The largest number of primers per direction, 0 for no
#' limit. The design then stops at the limit and reports the coverage it
#' reached.
#' @param repair.dimers Whether primers of pairs that form strong cross dimers
#' are replaced where the coverage can be kept (default \code{TRUE}). The
#' repair can take minutes for sets of hundreds of primers; \code{FALSE} skips
#' it, and the pairs are reported either way.
#' @param off.target Whether the binding of primers outside the allowed
#' regions of the templates is evaluated (default \code{TRUE}). Primers that
#' can give unintended products, at sites that bind less than 3 kcal/mol more
#' weakly than the primer does on target, are then replaced where the coverage
#' can be kept; the binding is reported, and it counts in the score. Only the
#' provided
#' templates are checked. \code{FALSE} switches it off: nothing is computed,
#' reported or scored for it, which also saves time. Use it if only the
#' detection of the templates counts.
#' @param repair.off.target Deprecated, use \code{off.target}; \code{FALSE} is
#' taken as \code{off.target = FALSE}.
#' @param check What to do about findings of \code{\link{check_templates}}:
#' \code{"warn"} (the default, and the option \code{openPrimeR.check} sets it
#' for a session) warns once, \code{"error"} stops, \code{"none"} does not
#' check. Errors of the check (no templates, duplicate IDs) always stop.
#'
#' @param partners A \code{Primers} object with the partner primers of the
#' reaction, such as the reverse primer in the constant region for a design of
#' forward primers (\code{NULL} by default), flagged or not; see the section
#' on partner primers of \code{\link{read_primers}}. The set is designed
#' for them: primers with a strong cross dimer or an unintended product with a
#' partner are replaced where the coverage can be kept. The partners are never
#' changed, and their melting temperature and properties do not limit the
#' design. \code{opti} holds them with the set, flagged in the column
#' \code{Partner}. \code{max.primers} counts the designed primers only.
#'
#' In version 2 the design runs on the native core. Candidates are all
#' substrings of the allowed binding regions with degenerate merges
#' (\code{\link{get_initial_primers}}); primers that exceed a limit of the
#' settings are rejected, and the others are penalized by their distance from
#' the constraints in units of a tolerance (\code{\link{score_primers}}).
#' Coverage counts a site if it meets the mismatch rules and the primer is
#' bound to at least the share \code{min_bound} of the site at the annealing
#' temperature (by default half of it, see \code{\link{ConstraintOptions}}). The
#' selection is greedy, followed by a local search that drops redundant primers
#' and swaps primers for better ones without losing coverage. No constraint is
#' relaxed and no loop repeats until a target is met: if the target cannot be
#' reached, the best set is returned with a report. \code{cur.results.loc},
#' \code{init.algo}, \code{conservation} and \code{opti.algo} no longer change
#' the result.
#'
#' @return \code{design_primers} returns \code{NULL}, with a warning that names
#' the rejecting constraints, if no candidate passes the limits of the settings
#' (for example when the binding regions are shorter than the primers).
#' Otherwise it returns a list with the following fields:
#' \describe{
#' \item{\code{opti}:}{A \code{Primers} object providing the designed primer set.}
#' \item{\code{used_constraints}:}{A list with \code{DesignSettings} objects
#' for each primer direction providing the settings used for the design (the
#' constraints are not relaxed).}
#' \item{\code{all_results}:}{A list containing objects of class \code{Primers}.
#' Each list entry corresponds to an optimal primer set for a given
#' melting temperature.}
#' \item{\code{all_used_constraints}:}{A list containing \code{DesignSettings} object for each optimized set in \code{all_results}.}
#' \item{\code{filtered}:}{The report of each direction (as \code{report}).}
#' \item{\code{input_checks}:}{The findings of \code{\link{check_templates}}
#' (\code{NULL} if \code{check = "none"}).}
#' \item{\code{report}:}{For each direction: the number of candidates and of
#' rejected candidates by limit, the size of the set and of the greedy set, a lower
#' bound of the number of primers, the coverage by number of primers, the best
#' subset of each smaller size, the templates that stay uncovered and why the
#' selection stopped.}
#' } 
#' @export
#' @examples
#' 
#' # Define PCR settings and primer criteria
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' # design only with minimal set of constraints
#' constraints(settings)$primer_length <- c("min" = 18, "max" = 18)
#' constraints(settings) <- constraints(settings)[c("primer_length", "primer_coverage")]
#' # Design primers for both directions
#' optimal.primers.greedy <- design_primers(template.df[1:2,], "both", settings)
#'
#' # Forward primers for the mouse IGHV leaders.
#' # The leader is replaced by the vector, so the primers may bind anywhere in it.
#' showcase <- system.file("extdata", "showcase", package = "openPrimeR")
#' mouse <- read_templates(
#'     file.path(showcase, "Mus_musculus_IGHV_templates.fasta"))
#' leaders <- regions_from_annotation(
#'     file.path(showcase, "Mus_musculus_IGHV_regions.gff3"), "signal_peptide")
#' mouse <- assign_binding_regions(mouse, regions = leaders)
#' mouse.settings <- read_settings(example_file("A_Taq_PCR_design.xml"))
#' # Covering 114 of the 115 templates takes 28 primers.
#' mouse.primers <- design_primers(mouse, "fw", mouse.settings)
#' nrow(mouse.primers$opti)
design_primers <- function(template.df, mode.directionality = c("both", "fw", "rev"),
     settings = NULL, init.algo =  c("naive", "tree"),
     opti.algo = c("Greedy", "ILP"),
     required.cvg = 1.0, timeout = Inf, max.degen = 16, conservation = 1.0,
     sample.name = NULL, cur.results.loc = NULL, 
     primer.df = NULL, updateProgress = NULL, max.primers = 0,
     repair.dimers = TRUE, off.target = TRUE,
     check = getOption("openPrimeR.check", "warn"),
     repair.off.target = NULL, partners = NULL) {
    deprecate_progress(updateProgress)
    unused <- c(init.algo = !missing(init.algo),
        conservation = !missing(conservation),
        cur.results.loc = length(cur.results.loc) != 0)
    for (name in names(unused)[unused]) {
        deprecate_v2(paste0("The argument '", name, "'"),
            "It has no effect.")
    }
    if (!missing(opti.algo) && !identical(opti.algo, "ILP")) {
        deprecate_v2("The argument 'opti.algo'",
            "Only the greedy optimizer exists.")
    }
    # never allow any binding outside the target region for designing
    init.algo <- match.arg(init.algo)

    # settings: argument, else stored configuration, else shipped (E5-11)
    given <- is(settings, "DesignSettings")
    resolved <- resolve_settings(settings)
    settings <- resolved$settings
    if (missing(max.degen) && !is.null(resolved$options) &&
        !is.na(resolved$options$max_degen)) {
        max.degen <- resolved$options$max_degen
    }
    if (missing(max.primers) && !is.null(resolved$options) &&
        isTRUE(resolved$options$max_primers > 0)) {
        max.primers <- resolved$options$max_primers
    }
    stored.threads <- resolved$options$threads
    if (isTRUE(stored.threads > 0) &&
        is.null(getOption("openPrimeR.threads"))) {
        old <- options(openPrimeR.threads = stored.threads)
        on.exit(options(old), add = TRUE)
    }
    if (!given) {
        say("Using ", resolved$source, ".")
    }
    mode.directionality <- match.arg(mode.directionality)
    opti.algo <- match.arg(opti.algo)
    if (opti.algo == "ILP") {
        deprecate_v2("'opti.algo = \"ILP\"'", "The greedy optimizer is used.")
        opti.algo <- "Greedy"
    }
    if (length(settings) == 0 || !is(settings, "DesignSettings")) {
        stop("Please provide a DesignSettings object.")
    }
    if (!is(template.df, "Templates")) {
        stop("Please supply a valid template data frame.")
    }
    template.df <- require_regions(template.df, mode.directionality)
    input_checks <- run_template_checks(template.df, mode.directionality,
        check)
    check_template_count(nrow(template.df))
    if (required.cvg < 0 || required.cvg > 1) {
        stop("Required coverage should be in [0,1].")
    }
    if (max.degen < 0) {
        stop("The maximal degeneracy should be positive.")
    }
    if (conservation < 0 || conservation > 1) {
        stop("The top-conservation percentile should be in [0,1].")
    }
    if (!isTRUE(repair.dimers) && !isFALSE(repair.dimers)) {
        stop("'repair.dimers' should be TRUE or FALSE.")
    }
    if (!is.null(repair.off.target)) {
        deprecate_v2("The argument 'repair.off.target'",
            "Use 'off.target': FALSE switches the off-target binding off.")
        if (!isTRUE(repair.off.target) && !isFALSE(repair.off.target)) {
            stop("'repair.off.target' should be TRUE or FALSE.")
        }
        if (!repair.off.target) {
            off.target <- FALSE
        }
    }
    if (!isTRUE(off.target) && !isFALSE(off.target)) {
        stop("'off.target' should be TRUE or FALSE.")
    }
    # check whether all required constraints are provided
    required.constraints <- c("primer_length", "primer_coverage")
    if (!all(required.constraints %in% names(constraints(settings)))) {
        stop("Please provide a settings object containing at least primer_length and primer_coverage as constraints.")
    }
    if (is.null(sample.name)) {
        if (nrow(template.df) >= 1)  {
            sample.name <- template.df$Run[1]
        }
    }
    if (sample.name == "") {
        # sample name should be different from "" for input from csv
        sample.name <- "openPrimeR"
    }
    allowed.region.definition <- conOptions(settings)$allowed_region_definition
    # check whether binding regions are long enough to design primers
    length.check <- check_init_primer_length(template.df, allowed.region.definition,
                    filters(settings)$primer_length, mode.directionality)
    if (!length.check) {
        # allowed region is too short
        my_warning("AllowedRegionTooShort", "The allowed binding region was too short. Please adjust the binding region such that primers can be created for all templates.")
        return(NULL)
    }
    if (length(primer.df) != 0 && !is(primer.df, "Primers")) {
        stop("primer.df is not a Primers object.")
    }
    partners <- as_partners(partners)
    # a partner among the given candidates is not one to choose from
    if (length(primer.df) != 0) {
        primer.df <- primer.df[!is_partner(primer.df), ]
        if (nrow(primer.df) == 0) {
            primer.df <- NULL
        }
    }
    tails <- primer_tails(settings)
    if (has_tails(tails)) {
        say("5' tails (not binding the templates): ", tail_text(tails),
            ". Dimers and hairpins are those of the whole oligos.")
        for (finding in tail_findings(tails, settings)) {
            warning(finding, call. = FALSE)
        }
        # candidates and partners that were entered with their tail
        untail <- function(given) {
            if (length(given) == 0) {
                return(given)
            }
            found <- strip_tails(given, tails)
            report_stripped(found)
            found$primers
        }
        primer.df <- untail(primer.df)
        partners <- untail(partners)
    }
    # design on the core: hard limits, penalties, greedy selection with local
    # search; no relaxation of constraints
    options <- design_options(settings)
    options$repair.dimers <- repair.dimers
    options$check.off.target <- off.target
    result <- design_primers_native(template.df, mode.directionality,
        settings, required.cvg, timeout, max.degen, primer.df, sample.name,
        max.primers, options = options, progress = updateProgress,
        partners = partners)
    if (is.list(result)) {
        result$input_checks <- input_checks
        # the next steps need them: check_constraints(result)
        result$templates <- template.df
        result$settings <- settings
        class(result) <- c("DesignResult", "list")
    }
    result
}
#' Augmentation of Optimized Primer Data.
#'
#' Adds the evaluation of melting_temp_diff and cross_dimerization info to
#' optimized sets.
#'
#' @param primer.df A primer data frame.
#' @param settings A \code{DesignSettings} object.
#' @return An updated primer data frame.
#' @keywords internal
update.opti.results <- function(primer.df, settings, template.df) {
    if (length(primer.df) == 0 || nrow(primer.df) == 0) {
        return(primer.df)
    }
    mode.directionality <- get_analysis_mode(primer.df)
    annealing.temp <- compute_annealing_temp(primer.df, mode.directionality, 
                                template.df, PCR(settings)$Na_concentration,
                                PCR(settings)$Mg_concentration, 
                                PCR(settings)$K_concentration, 
                                PCR(settings)$Tris_concentration, 
                                PCR(settings)$primer_concentration,
                                pcr_concentrations(PCR(settings))[5])
    # the differences are those of the evaluation of the set
    limit <- opti(settings)$melting_temp_diff
    if ("melting_temp_diff" %in% colnames(primer.df) && !is.null(limit)) {
        primer.df$EVAL_melting_temp_diff <- primer.df$melting_temp_diff <=
            limit["max"]
    }
    cross.dimer.df <- NULL
    if ("cross_dimerization" %in% names(constraints(settings))) {
        # here we have no_structs not set, since we want to annotate the designed data correctly
        cross.dimer.df <- compute_all_cross_dimers_frontend(
                    whole_oligos(primer.df, settings), PCR(settings)$primer_concentration, 
                    PCR(settings)$Na_concentration, PCR(settings)$Mg_concentration, 
                    PCR(settings)$K_concentration, PCR(settings)$Tris_concentration, 
                    annealing.temp, dntp_conc = pcr_concentrations(PCR(settings))[5])
    }
    if (length(cross.dimer.df) != 0) {
        # no entries in constraint.values when there's nothing to report ...
        primer.df <- update.constraint.values(primer.df, cross.dimer.df)
        primer.df$EVAL_cross_dimerization <- (primer.df$Cross_Dimer_DeltaG >= constraints(settings)$cross_dimerization["min"])
    }
    return(primer.df)
}

#' Check of Primer and Template Correspondence.
#'
#' Checks whether the primers relate to the correct templates.
#'
#' @param primer.df An object of class \code{Primers}.
#' @param template.df An object of class \code{Templates}.
#' @return \code{TRUE} if the primers and templates seem to correspond,
#' \code{FALSE} otherwise.
#' @keywords internal
check_correspondence <- function(primer.df, template.df) {
    # check whether primers and templates correspond to one another
    if (!"Covered_Seqs" %in% colnames(primer.df)) {
        # without the column, the evaluation says which templates it is for
        ev <- evaluation_if_possible(primer.df)
        return(is.null(ev) || identical(as.character(ev$templates$template),
            as.character(template.df$ID)))
    }
    cvd.seqs <- unlist(sapply(strsplit(primer.df$Covered_Seqs, split = ","), function(x) as.numeric(x)))
    if (length(cvd.seqs) == 0) {
        # no covered seqs -> always corresponds
        return(TRUE)
    }
    cvd.seqs <- cvd.seqs[!is.na(cvd.seqs)] # exclude primers for which cvg is not available.
    m <- match(cvd.seqs, template.df$Identifier)
    if (any(is.na(m))) {
        return(FALSE)
        msg <- paste("Could not match all coverage events to the input template data frame.",
            "Please check whether the primers and templates correspond.")
        stop(msg)
    } else {
        return(TRUE)
    }
}

#' @rdname Scoring
#' @name Scoring
#' @details
#' \code{score_primers} determines the penalty of a primer in the following way.
#' Let \code{d} be a vector indicating the absolute deviations from 
#' individual constraints and let \code{p} be the scalar penalty that
#' is assigned to a primer. We define
#' \deqn{p = \alpha \cdot \max_i d_i + \sum_i (1 - \alpha) \cdot d_i}
#' such that for large values of \code{alpha} the maximal deviation 
#' dominates giving rise to a local penalty (reflecting the largest
#' absolute deviation) and for small \code{alpha} the total deviation
#' dominates giving rise to a global penalty 
#' (reflecting the sum of constraint deviations). 
#' When \code{alpha} is 1 only the most extreme absolute deviation is
#' considered and when \code{alpha} is 0 the sum of all absolute 
#' deviations is computed.
#'
#' In version 2 the deviations are measured in units of a tolerance: the
#' distance between a constraint and its limit, or a fixed value where they are
#' equal. A degenerate primer is judged on its worst variant, and degeneracy in
#' the last 3 bases and N positions add a deviation each. A primer with a
#' forward and a reverse sequence has the larger penalty of the two.
#'
#' @return \code{score_primers} returns a data frame containing
#' scores for individual primers: the \code{Penalty}, the summed
#' \code{Deviation} and a column with the deviation of each scored property.
#' @export
#' @examples
#'
#' # Score the primers
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' primer.scores <- score_primers(primer.df, settings)
score_primers <- function(primer.df, settings = NULL, active.constraints = names(constraints(settings)), alpha = 0.5) {
    settings <- use_settings(settings)
    if (!is(primer.df, "Primers")) {
        stop("Please input a 'Primers' object as 'primer.df'.")
    }
    active <- intersect(active.constraints, names(penalty_properties))
    worst <- NULL
    tails <- primer_tails(settings)
    primer.df <- strip_tails(primer.df, tails)$primers
    for (column in c("Forward", "Reverse")) {
        sequences <- as.character(primer.df[[column]])
        if (length(sequences) == 0) {
            next
        }
        d <- primer_deviations(sequences, settings, active,
            tails = tails[[if (column == "Forward") "fw" else "rev"]])
        d[sequences == "" | is.na(sequences), ] <- 0
        worst <- if (is.null(worst)) d else pmax(worst, d)
    }
    if (is.null(worst)) {
        worst <- matrix(0, 0, 0)
    }
    penalty <- penalty_from_deviations(worst, alpha)
    data.frame(ID = primer.df$ID, Penalty = penalty,
        Deviation = rowSums(worst), worst, check.names = FALSE,
        stringsAsFactors = FALSE)
}
