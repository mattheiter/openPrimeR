# Notices for what changes in openPrimeR 2.

.v2.notice <- "is deprecated and will be removed in openPrimeR 2."

#' Warns About a Deprecated Function, Argument or Setting.
#'
#' @param what Name of what is deprecated.
#' @param instead Sentence naming the alternative.
#' @return Nothing; signals a deprecation warning.
#' @keywords internal
deprecate_v2 <- function(what, instead) {
    .Deprecated(msg = paste(what, .v2.notice, instead), package = "openPrimeR")
}

# The progress callback of the Shiny frontend (openPrimeRui, no longer
# maintained): arguments `updateProgress` are deprecated.
deprecate_progress <- function(updateProgress) {
    if (!is.null(updateProgress)) {
        deprecate_v2("The argument 'updateProgress'",
            "There is no replacement.")
    }
}

#' Evaluates Code Without Deprecation Notices.
#'
#' For calls that the package itself makes to deprecated functions.
#'
#' @param expr Expression to evaluate.
#' @return The value of \code{expr}.
#' @keywords internal
without_deprecation <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
        if (grepl(.v2.notice, conditionMessage(w), fixed = TRUE)) {
            invokeRestart("muffleWarning")
        }
    })
}

#' Settings of Version 1 that Were Removed.
#'
#' The coverage model, the efficiency constraints, the specificity and the
#' ratio of allowed off-target binding. Settings files that name them load
#' without them; objects saved with version 1 ignore them.
#'
#' @keywords internal
removed.settings <- c("primer_efficiency", "off_primer_efficiency",
    "coverage_model", "off_coverage_model", "primer_specificity",
    "allowed_other_binding_ratio")

#' Drops Removed Entries of a Settings File.
#'
#' Says which entries were left out. The files shipped with the package have
#' none.
#'
#' @param filename Path of the settings file.
#' @param con.setting The parsed settings, a list of named lists.
#' @return The settings without the removed entries.
#' @keywords internal
drop_removed_settings <- function(filename, con.setting) {
    found <- intersect(removed.settings, unlist(lapply(con.setting, names)))
    if (length(found) == 0) {
        return(con.setting)
    }
    message("The settings entries ", paste(sQuote(found), collapse = ", "),
        " no longer exist in openPrimeR 2 and were left out of ",
        basename(filename), ". See help(\"openPrimeR-deprecated\").")
    lapply(con.setting, function(entries) {
        entries[!names(entries) %in% removed.settings]
    })
}

#' Warns About Deprecated Entries of a Settings File.
#'
#' The files shipped with the package are not reported.
#'
#' @param filename Path of the settings file.
#' @param con.setting The parsed settings, a list of named lists.
#' @return Nothing; signals a deprecation warning.
#' @keywords internal
check_deprecated_settings <- function(filename, con.setting) {
    shipped <- system.file("extdata", "settings", package = "openPrimeR")
    if (normalizePath(dirname(filename)) == normalizePath(shipped)) {
        return(invisible(NULL))
    }
    deprecated <- c("hexamer_coverage", "stop_codon", "substitution",
        "use_taq_polymerase", "cycles")
    found <- intersect(deprecated, unlist(lapply(con.setting, names)))
    if (length(found) != 0) {
        deprecate_v2(
            paste0("The settings entry ", paste(sQuote(found), collapse = ", ")),
            "See help(\"openPrimeR-deprecated\").")
    }
    invisible(NULL)
}

#' Says What Changed for Settings Files of Version 1.
#'
#' Settings files are read with their meaning in openPrimeR 2 whatever version
#' wrote them. For files other than the ones shipped with the package, the
#' message says which of their entries mean something different now. Entries that
#' no longer exist are reported by \code{check_deprecated_settings}.
#'
#' @param filename Path of the settings file.
#' @param con.setting The parsed settings, a list of named lists.
#' @return The messages, invisibly; they are also signalled with
#' \code{message}.
#' @keywords internal
note_changed_settings <- function(filename, con.setting) {
    shipped <- system.file("extdata", "settings", package = "openPrimeR")
    if (normalizePath(dirname(filename)) == normalizePath(shipped)) {
        return(invisible(character(0)))
    }
    entries <- unlist(lapply(con.setting, names))
    notes <- character(0)
    energies <- intersect(c("annealing_DeltaG", "self_dimerization",
        "cross_dimerization", "secondary_structure"), entries)
    if (length(energies) != 0) {
        notes <- c(notes, paste0("Free energy cutoffs (",
            paste(energies, collapse = ", "), ") are read as free energies ",
            "at 37 degrees Celsius in openPrimeR 2, not at the annealing ",
            "temperature. Check that the values suit that temperature."))
    }
    melting <- intersect(c("melting_temp_range", "melting_temp_diff"), entries)
    if (length(melting) != 0) {
        notes <- c(notes, paste0("Melting temperatures (",
            paste(melting, collapse = ", "), ") are computed natively with ",
            "the primer concentration as the oligonucleotide concentration, ",
            "about 6 degrees Celsius higher than with MELTING. Check the ",
            "limits."))
    }
    if ("Input_Constraint_Boundaries" %in% names(con.setting) &&
        length(con.setting$Input_Constraint_Boundaries) != 0) {
        notes <- c(notes, paste0("Constraints are no longer relaxed. The ",
            "limits of the constraint boundaries set the tolerance of the ",
            "penalty of a primer."))
    }
    if (!"amino_acid_rule" %in% entries) {
        notes <- c(notes, paste0("Binding events with mismatches count only ",
            "if they change no amino acid of an expressed region (",
            "'amino_acid_rule'); set it to 0 to count as in version 1."))
    }
    for (note in notes) {
        message(note)
    }
    invisible(notes)
}

#' Deprecated Functions, Arguments and Settings.
#'
#' openPrimeR 2 is a rewrite of the computations of the package. The
#' following still works in this version but will be removed.
#'
#' @section Functions:
#' \itemize{
#' \item \code{runTutorial}: use the vignette.
#' \item \code{primer_significance}: no replacement.
#' \item \code{check_restriction_sites}: no replacement. Designed primers carry
#' no adapters, and the check needs the package \code{pwalign}.
#' \item \code{plot_penalty_vs_set_size}, \code{plot_primer_cvg},
#' \code{plot_primer_subsets}, \code{plot_constraint_fulfillment} and
#' \code{plot_cvg_constraints}: openPrimeR 2 merges these plots into fewer
#' views.
#' \item \code{plot_constraint_deviation}: use
#' \code{plot_constraint_fulfillment} (it shades the failed tiles by the
#' distance past the limit) and \code{plot_constraint}.
#' \item \code{plot_primer}: use \code{plot_primer_binding_regions}.
#' \item \code{score_conservation}, \code{select_regions_by_conservation} and
#' \code{plot_conservation}: use \code{suggest_binding_regions}.
#' }
#'
#' @section Arguments and values:
#' \itemize{
#' \item \code{opti.algo = "ILP"} of \code{design_primers}: use
#' \code{"Greedy"}.
#' \item \code{primer.length} of \code{assign_binding_regions}.
#' \code{optimize.region = TRUE} is an error.
#' \item \code{for.shiny} of \code{check_constraints}.
#' \item \code{frontend} of \code{read_settings}.
#' \item \code{updateProgress} of \code{check_constraints},
#' \code{design_primers}, \code{get_initial_primers} and \code{read_primers}
#' (a callback of the Shiny frontend, which is no longer maintained).
#' \item \code{merge.ambig = "merge"} of \code{read_primers}.
#' \item \code{per.mismatch = TRUE} of \code{plot_template_cvg}: use
#' \code{identity = TRUE}.
#' }
#'
#' @section Saved objects:
#' Primers, templates and settings saved with version 1 load and work.
#' \code{updateObject} removes what only the removed models used: the columns of
#' coverage models, efficiencies, specificity and off-target ratios of primers
#' and the removed settings entries.
#'
#' @section Settings:
#' \code{hexamer_coverage}, \code{stop_codon}, \code{substitution},
#' \code{use_taq_polymerase} and \code{cycles}: no calculation uses them.
#' \code{read_settings} reports them for files other than the ones shipped with
#' the package.
#'
#' @section Removed settings:
#' \code{primer_efficiency}, \code{off_primer_efficiency},
#' \code{coverage_model}, \code{off_coverage_model}, \code{primer_specificity}
#' and \code{allowed_other_binding_ratio} no longer exist. The efficiency and
#' coverage model constraints and the specificity were removed with the models
#' behind them; the off-target check of primer sets replaces the specificity.
#' \code{read_settings} leaves these entries out of a file and says so. Without
#' \code{allowed_other_binding_ratio} only binding events in the allowed region
#' count as coverage, as in the design settings of version 1; evaluation settings
#' of version 1 counted events outside the region when the ratio was not 0, so
#' their coverage can be lower now.
#'
#' @section Changed behaviour:
#' In openPrimeR 2, primers are by default not allowed to change amino acids in
#' expressed regions through mismatches, and constraints are scored instead of
#' being relaxed. Results will therefore differ.
#'
#' @name openPrimeR-deprecated
#' @keywords internal
NULL

#' The Coverage Definition of the Statistics
#'
#' Only the coverage that follows the rules of the settings ("constrained")
#' exists in the evaluation; "basic" (string matching without the rules) is
#' deprecated and gives the same.
#'
#' @param cvg.definition The argument as given.
#' @return \code{"constrained"}.
#' @keywords internal
coverage_definition <- function(cvg.definition) {
    cvg.definition <- match.arg(cvg.definition, c("constrained", "basic"))
    if (cvg.definition == "basic") {
        deprecate_v2("The coverage definition \"basic\"",
            "The coverage is that of the evaluation.")
    }
    "constrained"
}
