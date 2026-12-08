############
# Primer optimization algorithms
###########

#' @rdname PrimerDesign
#' @name PrimerDesign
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
#' You can select the used optimization algorithm via \code{optia.algo}, where
#' you can set "Greedy"; "ILP" is deprecated and also uses the greedy
#' algorithm, since the integer linear programs were removed.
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
#' @param repair.off.target Whether primers whose binding outside the allowed
#' regions of the templates can give unintended products are replaced where
#' the coverage can be kept (default \code{TRUE}). Only the provided templates
#' are checked; \code{FALSE} reports the binding without acting on it.
#' @param check What to do about findings of \code{\link{check_templates}}:
#' \code{"warn"} (the default, and the option \code{openPrimeR.check} sets it
#' for a session) warns once, \code{"error"} stops, \code{"none"} does not
#' check. Errors of the check (no templates, duplicate IDs) always stop.
#'
#' In version 2 the design runs on the native core. Candidates are all
#' substrings of the allowed binding regions with degenerate merges
#' (\code{\link{get_initial_primers}}); primers that exceed a limit of the
#' settings are rejected, and the others are penalized by their distance from
#' the constraints in units of a tolerance (\code{\link{score_primers}}).
#' Coverage counts a site if it meets the mismatch rules and binds with a free
#' energy of at most -11 kcal/mol at 37 degrees Celsius (provisional). The
#' selection is greedy, followed by a local search that drops redundant primers
#' and swaps primers for better ones without losing coverage. No constraint is
#' relaxed and no loop repeats until a target is met: if the target cannot be
#' reached, the best set is returned with a report. \code{cur.results.loc},
#' \code{init.algo}, \code{conservation} and \code{opti.algo} no longer change
#' the result.
#'
#' @return \code{design_primers} returns a list with the following fields:
#' \describe{
#' \item{\code{opti}:}{A \code{Primers} object providing the designed primer set.}
#' \item{\code{used_constraints}:}{A list with \code{DesignSettings} objects
#' for each primer direction providing the (possibly relaxed) constraints used
#' for designing the optimal primers.}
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
#' # design only with minimal set of constraints
#' constraints(settings)$primer_length <- c("min" = 18, "max" = 18)
#' constraints(settings) <- constraints(settings)[c("primer_length", "primer_coverage")]
#' # Design only forward primers using a greedy algorithm
#' optimal.primers.greedy <- design_primers(template.df[1:2,], "both", settings, init.algo = "naive")
design_primers <- function(template.df, mode.directionality = c("both", "fw", "rev"),
     settings = NULL, init.algo =  c("naive", "tree"),
     opti.algo = c("Greedy", "ILP"),
     required.cvg = 1.0, timeout = Inf, max.degen = 16, conservation = 1.0,
     sample.name = NULL, cur.results.loc = NULL, 
     primer.df = NULL, updateProgress = NULL, max.primers = 0,
     repair.dimers = TRUE, repair.off.target = TRUE,
     check = getOption("openPrimeR.check", "warn")) {
  
    # never allow any binding outside the target region for designing
    init.algo <- match.arg(init.algo)

    # settings: argument, else stored configuration, else shipped (E5-11)
    resolved <- resolve_settings(settings)
    settings <- resolved$settings
    if (missing(max.degen) && !is.null(resolved$options) &&
        !is.na(resolved$options$max_degen)) {
        max.degen <- resolved$options$max_degen
    }
    message("Using ", resolved$source, ".")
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
    if (!isTRUE(repair.off.target) && !isFALSE(repair.off.target)) {
        stop("'repair.off.target' should be TRUE or FALSE.")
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
    length.check <- check.init.primer.length(template.df, allowed.region.definition,
                    filters(settings)$primer_length, mode.directionality)
    if (!length.check) {
        # allowed region is too short
        my.warning("AllowedRegionTooShort", "The allowed binding region was too short. Please adjust the binding region such that primers can be created for all templates.")
        return(NULL)
    }
    if (length(primer.df) != 0 && !is(primer.df, "Primers")) {
        stop("primer.df is not a Primers object.")
    }
    if (length(cur.results.loc) != 0) {
        message("'cur.results.loc' is no longer used: the design writes no ",
            "diagnostic files; the report is part of the result.")
    }
    # design on the core: hard limits, penalties, greedy selection with local
    # search; no relaxation of constraints
    options <- design_options(settings)
    options$repair.dimers <- repair.dimers
    options$repair.off.target <- repair.off.target
    result <- design_primers_native(template.df, mode.directionality,
        settings, required.cvg, timeout, max.degen, primer.df, sample.name,
        max.primers, options = options, progress = updateProgress)
    if (is.list(result)) {
        result$input_checks <- input_checks
    }
    result
}
#' Augmentation of Optimized Primer Data.
#'
#' Adds melting_temp_diff and cross_dimerization info to optimized sets.
#'
#' @param primer.df A primer data frame.
#' @param settings A \code{DesignSettings} object.
#' @return An updated primer data frame.
#' @keywords internal
update.opti.results <- function(primer.df, settings, template.df) {
    if (length(primer.df) == 0 || nrow(primer.df) == 0) {
        return(primer.df)
    }
    mode.directionality <- get.analysis.mode(primer.df)
    annealing.temp <- compute_annealing_temp(primer.df, mode.directionality, 
                                template.df, PCR(settings)$Na_concentration,
                                PCR(settings)$Mg_concentration, 
                                PCR(settings)$K_concentration, 
                                PCR(settings)$Tris_concentration, 
                                PCR(settings)$primer_concentration,
                                pcr_concentrations(PCR(settings))[5])
    if ("melting_temp_diff" %in% colnames(primer.df)) {
        temp.diff <- get.melting.temp.diff(primer.df$Tm_C_fw, primer.df$Tm_C_rev)
        primer.df[, "melting_temp_diff"] <- temp.diff
        primer.df[, "EVAL_melting_temp_diff"] <- temp.diff <= opti(settings)$melting_temp_diff["max"]
    }
    cross.dimer.df <- NULL
    if ("cross_dimerization" %in% names(constraints(settings))) {
        # here we have no_structs not set, since we want to annotate the designed data correctly
        cross.dimer.df <- compute.all.cross.dimers.frontend(primer.df, PCR(settings)$primer_concentration, 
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
