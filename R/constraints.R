#' AbstractClass for Constraint Settings.
#'
#' The \code{ConstraintSettings} class encapsulates the constraints
#' on the physicochemical properties of primers.
#'
#' @slot status Named boolean vector indicating 
#' which of the possible constraints are active (\code{TRUE})
#' and which are not (\code{FALSE}).
#' @slot settings Named list containing the 
#' settings of the active constraints
#' @return An \code{AbstractConstraintSettings} object.
#' @keywords internal
AbstractConstraintSettings <- setClass("AbstractConstraintSettings",
    slots = c(status = "vector", settings = "list"),
)

#' Constraints on Primer Properties.
#'
#' The \code{ConstraintSettings} class encapsulates the constraints on the physicochemical properties of primers. It is part of a \code{\link{DesignSettings}} object; see \code{\link{constraints}} and \code{\link{constraintLimits}} for access.
#'
#' @rdname ConstraintSettings
#' @name ConstraintSettings
#' @aliases ConstraintSettings-class
#' @slot status Named boolean vector indicating
#' which of the possible constraints are active (\code{TRUE})
#' and which are not (\code{FALSE}).
#' @slot settings
#' For \code{ConstraintSettings}, a named list containing the settings for
#' the active constraints.
#' The list may contain the following fields:
#' \describe{
#' \item{primer_coverage:}{The required number of covered template sequences per
#' primer.}
#' \item{primer_length:}{The required lengths of primer sequences.}
#' \item{gc_clamp:}{The desired number of GCs at primer 3' termini.}
#' \item{gc_ratio:}{The desired ratio of GCs in primers
#'                  in terms of numbers in the interval [0,1].}
#' \item{no_runs:}{The accepted length homopolymer runs in a primer.}
#' \item{no_repeats:}{The accepted length of dinucleotide repeats in a primer.}
#' \item{self_dimerization:}{The lowest acceptable free energy [kcal/mol] for
#' the
#'                           interaction of a primer with itself. The free
#'                           energy is that
#'                            of the most stable dimer at 37 degrees Celsius,
#'                            computed with Primer3's thal.}
#' \item{melting_temp_range:}{The desired melting temperature (Celsius) of
#' primers.
#'                           Melting temperatures are computed with Primer3's
#'                           nearest-neighbor model.}
#' \item{melting_temp_diff:}{The maximal allowed difference between the melting
#' temperatures (Celsius)
#'                           of primers contained in the same set.}
#' \item{cross_dimerization:}{The lowest acceptable free energy [kcal/mol] for
#' the
#'                            interaction of a primer with another primer. The
#'                            free energy is that
#'                            of the most stable dimer at 37 degrees Celsius,
#'                            computed with Primer3's thal.}
#' \item{secondary_structure:}{The lowest acceptable free energy [kcal/mol] for
#' the
#'                             formation of primer secondary structures. The
#'                             free energy is that of the
#'                             most stable hairpin at 37 degrees Celsius, with
#'                             the DNA parameters of Primer3's thal.}
#'
#'
#' @section primer_coverage:
#' Computing the primer coverage involves identifying
#' which templates are expected to be amplified (covered) by which primers.
#' The \code{primer_coverage} constraint
#' determines the minimal and maximal number of coverage events per primer
#' that are required. The computation of primer coverage is governed
#' by the coverage constraints postulated via \code{\link{CoverageConstraints}}
#' and the constraint options defined via \code{\link{ConstraintOptions}}. 
#'
#' @section primer_length:
#' The length of a primer is defined by its number of bases. Typical
#' primers have lengths between 18 and 22. Longer primers may guarantee higher
#' specificities.
#'
#' @section gc_clamp:
#' The GC clamp refers to the presence of GCs at the 3' end of a primer.
#' For the \code{gc_clamp} constraint, we consider the number of 3' terminal GCs.
#' For example, the primer \emph{actgaaatttcaccg} has a GC clamp of length 3.
#' The presence of a GC clamp is supposed to aid the stability of the
#' polymerase complex. At the same time, long GC clamps should be avoided.
#'
#' @section no_runs:
#' Homopolymer runs (e.g. the primer \emph{aaaaa} has a run of 5 A's)
#' may lead to secondary structure formation and unspecific binding
#' and should therefore be avoided.
#'
#' @section no_repeats:
#' Dinucleotide repeats (e.g. the primer \emph{tatata} has 3 TA repeats)
#' should be avoided for the same reason a long homopolymer runs.
#'
#' @section Thermodynamic values:
#' The free energies and melting temperatures are computed with the
#' thermodynamics code of Primer3 (nearest neighbor model, DNA parameters) at
#' the salt, dNTP and primer concentrations of the \code{PCR_Conditions}. They
#' differ in the temperature they are stated at, which is why the cutoffs
#' of different constraints are not interchangeable:
#' \tabular{llll}{
#' Constraint \tab Temperature \tab Strongly negative (problematic) \tab Typical\cr
#' \code{self_dimerization}, \code{cross_dimerization} \tab 37 degrees Celsius \tab
#' \eqn{\le}{<=} -9 kcal/mol \tab 1 in 400 random pairs of 20-mers is below -9\cr
#' \code{secondary_structure} \tab 37 degrees Celsius \tab \eqn{\le}{<=} -3 kcal/mol \tab
#' most primers are between 0 and -2\cr
#' \code{melting_temp_range}, \code{melting_temp_diff} \tab - (a melting temperature) \tab -
#' \tab 55 to 75 degrees Celsius
#' }
#' The cutoffs of the shipped settings files follow this table: a structure
#' that is as stable as a binding event that counts as coverage (-9 kcal/mol at
#' 37 degrees Celsius) competes with the template for the primer. The
#' free energies at the annealing temperature of the PCR are weaker (less
#' negative) than at 37 degrees Celsius, by about 4 kcal/mol at 55 degrees
#' Celsius. The melting temperature uses the primer concentration for the
#' oligonucleotide concentration, which gives values about 6 degrees Celsius
#' higher than programs that assume a different one, such as MELTING. Use
#' the ranges of the shipped settings as a guide and do not carry cutoffs of
#' other programs or of version 1 over without converting them.
#'
#' @section self_dimerization:
#' Self dimerization refers to a primer that binds to itself rather than
#' to one of the templates. Primers exhibiting self dimers should
#' be avoided as they may prevent the primer from amplifying the templates.
#' Therefore primers with small free energies of dimerization should 
#' be avoided. The free energy of the most stable dimer is computed at 37
#' degrees Celsius.
#'
#' @section melting_temp_range:
#' The melting temperature is the temperature at which 50% of the primers
#' are in duplex with templates and 50% are still present as random coils.
#' Hence, primers exhibiting high melting temperatures have high affinities
#' to the templates, while primers with small melting temperatures
#' have small affinities. The melting temperature is computed at the primer concentration
#' of the PCR conditions. The melting temperatures of the primers
#' determine the annealing temperature of the PCR, which is why
#' the melting temperatures of the primers should not deviate too much (see
#' \code{melting_temp_diff}).
#'
#' @section melting_temp_diff:
#' The differences between the melting temperatures of primers in a
#' set of primers should not deviate too much as the annealing temperaturte
#' of a PCR should be based on the smallest melting temperature
#' of a primer in the set. If there are other primers in the set 
#' exhibiting considerably higher melting temperatures,
#' these primers may bind inspecifically due to the low annealing temperature.
#'
#' @section cross_dimerization:
#' When two different primers bind to each each other rather than
#' to the templates, this is called cross dimerization.
#' Cross dimerization should be prevent at all costs because
#' such primers cannot effectively amplify their target templates.
#' Cross dimerizing primers can be excluding primers
#' exhibiting small free energies of cross dimerization, which are
#' computed at 37 degrees Celsius.
#'
#' @section secondary_structure:
#' When a primer exhibits secondary structure, this may prevent it from
#' binding to the templates. To prevent this, 
#' primers with low free energies of secondary structure formation
#' can be excluded. The free energy is that of the most stable hairpin at
#' 37 degrees Celsius, computed with Primer3's thal.
#'
#' @return The \code{ConstraintSettings} constructor defines a new
#' \code{ConstraintSettings} object.
#' @export
#' @examples
#'
#' # Initializing a new 'ConstraintSettings' object:
#' constraint.settings <- new("ConstraintSettings")
#' # Retrieving the constraint settings from a 'DesignSettings' object:
#' data(Ippolito) # loads a 'DesignSettings' object into 'settings'
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' constraints(settings)
#' # Modifying the constraint settings:
#' constraints(settings)$no_runs["max"] <- 10
#' constraints(settings) <- constraints(settings)[names(constraints(settings)) != "gc_clamp"]
ConstraintSettings <- setClass("ConstraintSettings", contains="AbstractConstraintSettings",
    slots = c( # constructor arguments:
            status = "vector",
            settings = "list"
            ),
    # define initial values using prototype
    prototype = prototype(status = {
            possible.constraints <- c("primer_coverage", "primer_length", 
                "gc_clamp", "gc_ratio","no_runs",
                       "no_repeats", "self_dimerization", "melting_temp_diff",
                       "melting_temp_range", "cross_dimerization", 
                       "secondary_structure")
            cons <- rep(FALSE, length(possible.constraints))
            names(cons) <- possible.constraints
            cons
        },
        settings = list() # no active constraints initially
   ),
    validity=function(object)
    {
        return(check_constraint_settings_validity(object))
    }
)
setMethod("initialize", "ConstraintSettings",
    function(.Object, ...) {
        .Object <- callNextMethod(...)  # passed to parent constructor
        .Object
})
setMethod("show", "ConstraintSettings", function(object) {
    print(constraints_to_df(object@settings, out.names = "Target range"))
    invisible()
})
check_abstract_constraint <- function(settings) {
    # checks for errors when defining abstract constraints
    errors <- NULL
    classes <- vapply(settings, function(x) class(x)[1], character(1))
    if (!all(classes %in% c("numeric", "integer"))) {
        msg <- "Please provide only numeric constraints."
        errors <- c(errors, msg)
    }
    # check for interval property of the constraints:
    interval.check <- check_interval(settings)
    #print("checked interval:")
    #print(interval.check)
    if (!is.logical(interval.check)) {
        errors <- c(errors, interval.check)
    }
    return(errors)
}

#' Check the Validity of the Constraint Settings.
#'
#' Checks whether the status and the active constraints match.
#' Determines whether the constraints are allowed/known.
#'
#' @param object An \code{AbstractConstraintSettings} object.
#' @return \code{TRUE} if the constraint settings are valid, the errors
#' (text) otherwise.
#' @keywords internal
check_constraint_settings_validity <- function(object) {
    # store errors here:
    errors <- character(0)
    # create reference objects for checking possible fields of the settings
    if (is(object, "ConstraintSettings")) {
        ref.object <- ConstraintSettings() # containing all possible constraints
    } else if (is(object, "CoverageConstraints")) {
        ref.object <- CoverageConstraints()
    } else if (is(object, "ConstraintOptions")) {
        ref.object <- ConstraintOptions()
    } else if (is(object, "PCR_Conditions")) {
        ref.object <- PCR_Conditions()
    } else {
        msg <- paste0("Unknown class: ", class(object))
        errors <- c(errors, msg)
    }
    # possible constraints should always stay the same:
    # objects of earlier versions lack the optional options added since
    new.options <- setdiff(names(ref.object@status), names(object@status))
    # entries that version 1 knew and version 2 removed are tolerated
    known <- c(names(ref.object@status), removed.settings)
    if (length(names(object@status)) == 0 ||
    any(!names(object@status) %in% known) ||
    any(ref.object@status[new.options])) {
        m <- match(names(object@status), known)
        idx <- which(is.na(m))
        error <- paste0("'status' was modified from the default.",
                    "Unknown constraint: ",
                    paste0(names(object@status)[idx], collapse = ","))
        errors <- c(errors, error)
    } 
    # if a constraint is active, it should have a setting:
    active.cons <- names(object@status)[which(object@status)]
    if (any(!active.cons %in% names(object@settings))) {
        error <- "All active constraints should have a setting."
        errors <- c(errors, error)
    }
    # if a constraint has a setting, it should be active
    setting.cons <- names(object@settings)
    if (length(setting.cons) != 0 &&
        any(!setting.cons %in% known)) {
        error <- "Constraint with setting wasnt' active."    
        errors <- c(errors, error)
    }
    # check the types of the constraint settings:
    if (is(object, "ConstraintSettings") || is(object, "CoverageConstraints")) {
        #print("cvg interval check")
        #print(object@settings)
        # check interval properties for the constraints
        #############
        settings <- NULL
        if (is(object, "ConstraintSettings")) {
            cur.settings <- object@settings
        } else if (is(object, "CoverageConstraints")) {
            cur.settings <- object@settings
        }
        cur.errors <- check_abstract_constraint(cur.settings)
        errors <- c(errors, cur.errors)
    } else if (is(object, "ConstraintOptions") || is(object, "PCR_Conditions")) {
        # check mandatory options for the other settings
        m <- match(names(ref.object@settings), names(object@settings))
        if (any(is.na(m))) {
            idx <- which(is.na(m))
            msg <- paste0("There were missing mandatory settings: ", 
                 paste0(names(constraints(ref.object))[idx], collapse = ","))
            errors <- c(errors, msg)
        }
        # check values of options
        if (is(object, "ConstraintOptions")) {
            # character options:
            region.ok <- match.arg(constraints(object)$allowed_region_definition, c("within", "any"))
            hexamer.ok <- match.arg(constraints(object)$hexamer_coverage, c("active", "inactive"))
            # other options should be numeric: 
            flag <- constraints(object)$exact_binding_energy
            if (length(flag) > 0 && !(length(flag) == 1L &&
                    (is.logical(flag) || flag %in% c(0, 1) ||
                    toupper(flag) %in% c("TRUE", "FALSE")))) {
                errors <- c(errors,
                    "'exact_binding_energy' should be TRUE or FALSE.")
            }
            for (name in tail_options) {
                errors <- c(errors,
                    tail_problem(name, constraints(object)[[name]]))
            }
            sel <- which(!names(constraints(object)) %in% c("allowed_region_definition", "hexamer_coverage", "exact_binding_energy", tail_options))
            classes <- sapply(constraints(object)[sel], class)
            if (!all(classes %in% c("numeric", "integer"))) {
                msg <- paste0("Incorrect option class: should have been numeric.")
                errors <- c(errors, msg)
            }
        }
        # check values of PCR
        if (is(object, "PCR_Conditions")) {
            if (!is(constraints(object)$use_taq_polymerase, "logical")) {
                msg <- "'use_taq_polymerase' should be logical."
                errors <- c(errors, msg)
            }
            # other PCR conditions should be numeric:
            sel <- which(!names(constraints(object)) %in% c("use_taq_polymerase"))
            classes <- sapply(constraints(object)[sel], class)
            if (!all(classes %in% c("numeric", "integer"))) {
                msg <- paste0("Incorrect class for PCR setting: should have been numeric.")
                errors <- c(errors, msg)
            }
            # warn about Tris if != 0 due to MELTING bug
            if ("Tris_concentration" %in% names(constraints(object))
                && constraints(object)$Tris_concentration != 0) {
                    warning("Tris_concentration should remain at 0 since melting temperature estimate is unstable otherwise.")
            }
        }
    } 
    # TRUE, or the errors: the validity method of the classes reports them
    if (length(errors) == 0) TRUE else errors
}

#' Conditions for Primer Coverage.
#'
#' The \code{CoverageConstraints} class encapsulates the conditions under which the coverage of primers is evaluated. It is part of a \code{\link{DesignSettings}} object; see \code{\link{cvg_constraints}} for access.
#'
#' @rdname CoverageConstraints
#' @name CoverageConstraints
#' @aliases CoverageConstraints-class
#' @slot status Named boolean vector indicating
#' which of the possible constraints are active (\code{TRUE})
#' and which are not (\code{FALSE}).
#' @slot settings
#' For \code{CoverageConstraints}, a named list with constraint options. Each
#' list entry should have an entry \code{min} and/or \code{max}
#' in order to indicate the minimal and maximal allowed values,
#' respectively.
#' The following identifiers can be used as coverage constraints:
#' \describe{
#' \item{\code{annealing_DeltaG}:}{No longer a setting: a binding site counts
#' as coverage if the primer is bound to half of it or more at the annealing
#' temperature (\code{annealing_temp}, else 5 degrees Celsius below the lower
#' end of \code{melting_temp_range}). Settings files that name it are read
#' without it.}
#' \item{\code{stop_codon}, \code{substitution}:}{No longer have an effect.
#' Where a binding region is expressed, which is the default, a binding event
#' with mismatches counts only if it changes no amino acid. A mismatch that
#' creates a stop codon changes the amino acid and is therefore excluded as
#' well, and no number of stop codons or substitutions can be allowed as
#' in version 1. Declare a region as not expressed with
#' \code{assign_binding_regions} (or set \code{amino_acid_rule} to 0) to
#' count such events; then neither stop codons nor substitutions are checked.}
#' \item{\code{terminal_mismatch_pos}:}{The position relative to
#' the primer 3' terminal end for which mismatch binding events should be
#' allowed,
#' where the last base in a primer is indicated by position \code{1}.
#' For example, setting the minimal value of \code{terminal_mismatch_pos}
#' to \code{7} means that only coverage events that do not have a terminal
#' mismatch
#' within the last 6 bases of the primer are allowed. A mismatch at the last
#' base never counts (the default and the least value of 2), as in the design,
#' which uses the same rule.}
#' }
#'
#' @return The \code{CoverageConstraints} constructor initializes a new
#' \code{CoverageConstraints} object.
#' @note
#' The coverage constraints are computed by the package itself; no external
#' program is needed.
#' @export
#' @examples
#' 
#' # Initialize a new 'CoverageConstraints' object:
#' cvg.constraints <- new("CoverageConstraints")
#' # Retrieving the coverage constraints from a 'DesignSettings' object:
#' data(Ippolito) # loads a 'DesignSettings' object into 'settings'
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' cvg_constraints(settings)
#' # Modifying the coverage constraints
#' cvg_constraints(settings)$terminal_mismatch_pos["min"] <- 3
CoverageConstraints <- setClass("CoverageConstraints", contains="AbstractConstraintSettings",
    prototype = prototype(status = {
            possible.constraints <- c("stop_codon", "substitution", 
                "terminal_mismatch_pos")
            cons <- rep(FALSE, length(possible.constraints))
            names(cons) <- possible.constraints
            cons
        },
        settings = list() # no active constraints initially
   ),
    validity=function(object)
    {
        return(check_constraint_settings_validity(object))
    }
)
setMethod("show", "CoverageConstraints", function(object) {
    print(constraints_to_df(object@settings, out.names = "Setting"))
    invisible()
})
setMethod("initialize", "CoverageConstraints",
    function(.Object, ...) {
        .Object <- callNextMethod(...)  # passed to parent constructor
        .Object
})

#' Options for Constraint Computations.
#'
#' The \code{ConstraintOptions} class encapsulates the options for constraint computations and for \code{\link{design_primers}}. It is part of a \code{\link{DesignSettings}} object; see \code{\link{conOptions}} for access.
#'
#' @rdname ConstraintOptions
#' @name ConstraintOptions
#' @aliases ConstraintOptions-class
#' @slot status Named boolean vector indicating
#' which of the possible constraints are active (\code{TRUE})
#' and which are not (\code{FALSE}).
#' @slot settings
#' For \code{ConstraintOptions}, a named list with constraint options.
#' The following fields are permissible:
#' \describe{
#' \item{allowed_mismatches:}{The maximal number of allowed mismatches between
#' a primer and a template sequence. If the number of mismatches of a primer
#' with a template exceeds the specified value, the primer is not considered
#' to cover the corresponding template when the coverage is being computed.}
#' \item{amino_acid_rule (optional):}{\code{1}, if absent, or \code{0}. With
#' \code{1}, a binding
#' event with mismatches in an expressed binding region counts only if it
#' changes no
#' amino acid, which includes a new stop codon (see
#' \code{assign_binding_regions}). \code{0} switches the rule off for all
#' templates, so that every event up to \code{allowed_mismatches} counts, as in
#' version 1. Use it to
#' reproduce results of version 1.}
#' \item{allowed_region_definition:}{The definition of the target
#' binding regions that is used for evaluating the coverage.
#' In case that \code{allowed_region_definition} is \code{within}, primers have
#' to lie within the allowed binding region.
#' If \code{allowed_region_definition} is \code{any}, primers only have to
#' overlap with the target binding region.}
#' \item{hexamer_coverage:}{If \code{hexamer_coverage} is set to "active",
#' primers whose 3' hexamer (the last 6 bases) is fully complementary to the
#' corresponding
#' template region are automatically considered to cover the template.
#' If \code{hexamer_coverage} is set to \code{inactive},
#' hexamer complementarity does not guarantee template coverage.}
#' }
#'
#' The following optional fields hold the values of \code{design_primers}.
#' A settings object that lacks a field takes the default in brackets. The
#' free energies are in kcal/mol at 37 degrees Celsius. Whether a site counts
#' as coverage is decided at the annealing temperature, the same for design
#' and evaluation (see the coverage constraints).
#' \describe{
#' \item{amplicon_min, amplicon_max:}{The allowed length of an amplicon in
#' base pairs (70 and 5000, what standard Taq polymerase manages; a long
#' PCR needs a higher maximum and a suitable polymerase). The limits are hard: a
#' template that no pair of binding sites can amplify within them is not
#' covered. An empty \code{amplicon_max} (\code{NA_real_}) removes the upper
#' limit, for a long PCR with a suitable polymerase.}
#' \item{cross_dimer_cutoff:}{The free energy below which a pair of primers of
#' the set is repaired (-11).}
#' \item{cross_dimer_outer_cutoff:}{The free energy that a replacement of a
#' primer may never introduce for another primer of the set (-13).}
#' \item{off_target_cutoff:}{The free energy from which a site outside the
#' allowed region counts as off-target binding (-9). Such a site counts against
#' its primer only if it can give a product and binds less than 3 kcal/mol
#' more weakly than the primer does on target.}
#' \item{min_bound:}{The share of a binding site that has to be bound by the
#' primer at the annealing temperature for the site to count as coverage (0.5,
#' which is the melting temperature of the site; 0 lets every site count). The
#' annealing temperature is \code{annealing_temp} of the PCR conditions, or
#' else 5 degrees Celsius below the lower end of \code{melting_temp_range}.
#' The free energies that are reported stay at 37 degrees Celsius.
#' \code{min_bound} and \code{primer_concentration} together set a cutoff;
#' the value is not the share that is bound in the tube, where each primer has
#' only a part of the total concentration. With 200 nM in total and the
#' default of 0.5, a template at the cutoff gives, by a binding equilibrium,
#' about 4 times less product than a matching one in a set of 11 primers, 5
#' times less with 16 and 13 times less with 49. These estimates leave out the
#' competition between primers and the plateau of the PCR and were not tested
#' in the lab. So keep the total concentration: dividing it by the number of
#' primers while keeping 0.5 rejects sites that the default accepts.}
#' \item{weak_coverage:}{The binding quality below which a covered template
#' counts as weakly covered (0.25).}
#' \item{lambda, beta, saturation, mismatch_factor:}{The strictness of the
#' penalty (0.3), the weight of the binding quality (2), the number of
#' kcal/mol below the cutoff of the coverage gate from which the binding
#' quality is 1 (4) and the factor by which a mismatch lowers it (0.5).}
#' \item{merge_delta:}{How much worse, in units of the tolerance of the penalty,
#' a degenerate primer may be than the worst primer that it merges (0.5).}
#' \item{local_iterations, seed:}{The number of rounds of the local search
#' (100) and the seed of its random choices (1).}
#' \item{set_lambda, set_kappa:}{The weights of the penalty and the binding
#' quality in the score of a primer set (0.1 and 0.25). \code{set_gamma} is
#' still read but no longer used: the number of primers is not part of the
#' score.}
#' \item{max_primers_per_reaction:}{The largest number of primers that are
#' mixed in one reaction (20), partner primers included. A design that needs
#' more also divides its set into pools, one per reaction, in \code{x$pools}
#' (see \code{\link{pool_summary}}); the set itself is unchanged. It differs
#' from \code{max.primers} of \code{\link{design_primers}}, which limits the
#' design (per direction) and costs coverage.}
#' \item{nonbinding_tail_fw, nonbinding_tail_rev:}{A sequence that is ordered at
#' the 5' end of every forward or reverse primer and does not bind the
#' templates, such as a sequencing adapter. IUPAC bases, 5' to 3' as ordered:
#' the reverse tail is not given as its reverse complement. Empty by default.
#' The columns \code{Forward} and \code{Reverse} of the primers hold the binding
#' part only; a primer that is entered with its tail has it removed by
#' \code{\link{check_constraints}}. Coverage, mismatches, melting temperature,
#' GC, length limits and off-target binding are those of the binding part;
#' dimers and hairpins are those of the whole oligo. An \code{N} of a tail (a
#' random barcode or spacer) pairs with nothing. Of an oligo of more than 60
#' bases, the 60 at its 3' end are taken for dimers and hairpins.}
#' \item{exact_binding_energy:}{\code{TRUE} (the default) takes the free
#' energy of a binding site as thal finds it, with loops and bulges of up to
#' 30 bases. \code{FALSE} limits them to 10 bases, which makes the coverage
#' calculation of a design about 20\% faster (1,500 templates: 21 s instead of
#' 26 s), and raises the energy of the few sites whose best structure has a
#' longer loop: on sites of 18 to 30 bases with up to 12 mismatches, 0.13\% of
#' the sites that pass a gate of -9 kcal/mol no longer do. Set it to
#' \code{FALSE} if the run time of a design with many templates is
#' prohibitive; designs with and without it differ slightly at the boundary of
#' the gate.}
#' }
#'
#' @return The \code{ConstraintOptions} constructor returns
#' a new \code{ConstraintOptions} object.
#' @export
#' @examples
#' 
#' # Initialize a new 'ConstraintOptions' object:
#' constraint.options <- new("ConstraintOptions")
#' # Retrieve the constraint options from a 'DesignSettings' object:
#' data(Ippolito) # loads a 'DesignSettings' object into 'settings'
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' conOptions(settings)
#' # Allow fewer mismatches:
#' conOptions(settings)$allowed_mismatches <- 3
ConstraintOptions <- setClass("ConstraintOptions", contains="AbstractConstraintSettings",
    prototype = prototype(status = {
        # set mandatory options to TRUE
        option.status <- c("allowed_mismatches" = TRUE,
                          "allowed_region_definition" = TRUE, "hexamer_coverage" = FALSE,
                          "amino_acid_rule" = FALSE,
                          # design values (ticket E9-19), optional
                          structure(rep(FALSE, 21L), names = c("min_bound",
                              "amplicon_min",
                              "amplicon_max", "cross_dimer_cutoff",
                              "cross_dimer_outer_cutoff", "off_target_cutoff",
                              "weak_coverage", "lambda", "beta", "saturation",
                              "mismatch_factor", "merge_delta",
                              "local_iterations", "seed", "set_lambda",
                              "set_kappa", "set_gamma", "exact_binding_energy",
                              "nonbinding_tail_fw", "nonbinding_tail_rev",
                              "max_primers_per_reaction")))
        option.status
    }, 
    # ensure that 'settings' reflects the option status (mandatory should be present in default):
    settings = list("allowed_mismatches" = 7,
                    "allowed_region_definition" = "within")
   ),
   validity=function(object) {
        return(check_constraint_settings_validity(object))
    }
)
setMethod("show", "ConstraintOptions", function(object) {
    print(create_options_table(object@settings))
    invisible()
})
setMethod("initialize", "ConstraintOptions",
    function(.Object, ...) {
        .Object <- callNextMethod(...)  # passed to parent constructor
        .Object
})

#' PCR Conditions.
#'
#' The \code{PCR_Conditions} class encapsulates the PCR conditions for the computation of primer properties. It is part of a \code{\link{DesignSettings}} object; see \code{\link{PCR}} for access.
#'
#' @rdname PCR_Conditions
#' @name PCR_Conditions
#' @aliases PCR_Conditions-class
#' @slot status Named boolean vector indicating
#' which of the possible constraints are active (\code{TRUE})
#' and which are not (\code{FALSE}).
#' @slot settings
#' For \code{PCR_Conditions}, a named list with PCR conditions.
#' The following fields are possible:
#' \describe{
#' \item{\code{use_taq_polymerase}:}{Deprecated: no calculation uses it. Kept
#' as a logical so that settings of version 1 stay valid.}
#' \item{\code{annealing_temp} (optional):}{The annealing temperature of the
#' PCR in Celsius. Binding sites count as coverage if the primer is bound to
#' half of the site or more at this temperature (\code{min_bound}), and the
#' binding strength classes of \code{\link{design_summary}} are given for it.
#' If it is given, a design explores one melting temperature window, in which
#' the lowest primer melts 5 degrees above it, instead of all windows, which is
#' faster; the design stops with a message if no primer melts that high. A
#' melting temperature range below that is overruled with a message. If it is
#' not provided, it is 5 degrees below the lower end of the
#' \code{melting_temp_range} of the constraints. Free energies that are
#' reported stay at 37 degrees Celsius. \code{\link{setup_wizard}} asks for it.}
#' \item{\code{cycles} (optional):}{Deprecated: no calculation uses it.}
#' \item{\code{Na_concentration}:}{The molar concentration of monovalent sodium
#' ions.}
#' \item{\code{Mg_concentration}:}{The molar concentration of divalent magnesium
#' ions.}
#' \item{\code{K_concentration}:}{The molar concentration of monovalent
#' potassium ions.}
#' \item{\code{Tris_concentration}:}{The molar concentration of the
#' Tris(hydroxymethyl)-aminomethan buffer.}
#' \item{\code{dNTP_concentration} (optional):}{The molar concentration of all
#' dNTPs together, which bind magnesium
#' and so lower its effect on the free energies. Without it, 0.0008 (0.2 mM of
#' each) is assumed. It is 0.8 in the XML, which has mM.}
#' \item{\code{primer_concentration}:}{The molar concentration of the primer
#' mix as the protocol states it, all primers together (200 nM by default).
#' Enter that total; do not divide it by the number of primers. The
#' calculations use the value for each primer, partner primers included. A
#' single primer that all targets share, such as a reverse primer in the
#' constant region, is used at this concentration in the protocol. See
#' \code{min_bound} in \code{\link{ConstraintOptions}} for what this means for
#' the coverage.}
#' \item{\code{template_concentration}:}{The molar concentration of the PCR
#' templates.}
#' }
#'
#' @return The \code{PCR_Conditions} constructor defines a new \code{PCR_Conditions} object.
#' @export
#' @examples
#' 
#' # Initialize a new 'PCR_Conditions' object:
#' PCR.conditions <- new("PCR_Conditions")
#' # Retrieving the PCR conditions from a 'DesignSettings' object:
#' data(Ippolito) # loads a 'DesignSettings' object into 'settings'
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' PCR(settings)
#' # Modifying the PCR conditions:
#' PCR(settings)$Mg_concentration <- 0.002
PCR_Conditions <- setClass("PCR_Conditions", contains="AbstractConstraintSettings",
    prototype = prototype(status = {
        # set mandatory options to TRUE
        option.status <- c("use_taq_polymerase" = TRUE, "annealing_temp" = FALSE,
                        "Na_concentration" = TRUE, "Mg_concentration" = TRUE,
                        "K_concentration" = TRUE, "Tris_concentration" = FALSE,
                        "dNTP_concentration" = FALSE,
                        "primer_concentration" = TRUE, "template_concentration" = TRUE,
                        "cycles" = FALSE)
        option.status
    }, 
    # ensure that 'settings' reflects the option status (mandatory should occur in settings):
    settings = list("use_taq_polymerase" = TRUE, "Na_concentration" = 0,
                    "Mg_concentration" = 0.0015, "K_concentration" = 0.05, 
                    "Tris_concentration" = 0, "primer_concentration" = 2e-07,
                    "template_concentration" = 1.28e-11)
   ),
   validity=function(object) {
        return(check_constraint_settings_validity(object))
    }
)
setMethod("show", "PCR_Conditions", function(object) {
    print(create_PCR_table(object@settings))
    invisible()
})

setMethod("initialize", "PCR_Conditions",
    function(.Object, ...) {
        .Object <- callNextMethod(...)  # passed to parent constructor
        .Object
})
