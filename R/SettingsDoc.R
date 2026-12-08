#' Settings Functionalities.
#'
#' @rdname Settings
#' @name Settings
#' @description
#' \describe{
#' \item{\code{DesignSettings}}{The \code{DesignSettings} class encapsulates all settings 
#' for designing and evaluating primer sets. 
#' Upon loading an XML file, the \code{DesignSettings} class checks whether
#' the defined constraints can be applied by identifying whether 
#' the requirements for external programs are fulfilled. 
#' If the requirements are not fulfilled, the affected constraints 
#' are removed from the loaded \code{DesignSettings} object
#' and a warning is issued.
#' The loaded constraints are automatically ordered according to
#' the option \code{openPrimeR.constraint_order} such that 
#' the runtime of the \code{\link{design_primers}} and \code{\link{filter_primers}}
#' functions is optimized.}
#' \item{\code{constraints}}{Gets the active constraints of the provided
#' \code{DesignSettings} object.}
#' \item{\code{constraints<-}}{Sets the active constraints of the provided
#' \code{DesignSettings} object.}
#' \item{\code{cvg_constraints}}{Gets the coverage constraints of the provided
#' \code{DesignSettings} object.}
#' \item{\code{cvg_constraints<-}}{Sets the coverage constraints of the provided
#' \code{DesignSettings} object.}
#' \item{\code{conOptions}}{Gets the constraint settings of the provided 
#' \code{DesignSettings} object.}
#' \item{\code{conOptions<-}}{Sets the constraint settings of the provided
#' \code{DesignSettings} object.}
#' \item{\code{constraintLimits}}{Gets the constraint limits that are defined in the provided 
#' \code{DesignSettings} object.}
#' \item{\code{constraintLimits<-}}{Sets the constraint limits of the provided 
#' \code{DesignSettings} object.}
#' \item{\code{PCR}}{Gets the PCR conditions that are defined in the provided
#' \code{DesignSettings} object.}
#' \item{\code{PCR<-}}{Sets the PCR conditions that are defined in the provided
#' \code{DesignSettings} object.}
#' \item{\code{ConstraintSettings}}{The \code{ConstraintSettings} class encapsulates the constraints
#' on the physicochemical properties of primers.}
#' \item{\code{CoverageConstraints}}{The \code{CoverageConstraints} class encapsulates the conditions
#' under which the coverage of primers is evaluated.}
#' \item{\code{PCR_Conditions}}{The \code{PCR_Conditions} class encapsulates the PCR conditions
#' for the computation of primer properties.}
#' \item{\code{ConstraintOptions}}{The \code{ConstraintOptions} class encapsulates the options
#' for constraint computations.}
#' \item{\code{parallel_setup}}{Registers the specified number of cores
#' with the parallel backend and sets the number of threads of the native
#' computations.}
#' }
#' @slot Input_Constraints A \code{\link{ConstraintSettings}} object specifying the 
#' desired target value ranges for primer properties. 
#' @slot Input_Constraint_Boundaries A \code{\link{ConstraintSettings}} object specifying
#' the limits beyond which a primer candidate is rejected during the primer design procedure.
#' This slot may contain the same fields as the \code{Input_Constraints} slot,
#' but the specified desired ranges should be at least as general as
#' those specified in the \code{Input_Constraints} slot.
#' @slot Coverage_Constraints A \code{\link{CoverageConstraints}} object specifying
#' the constraints for computing the primer coverage. 
#' @slot PCR_conditions A \code{\link{PCR_Conditions}} object specifying the PCR-related settings. 
#' @slot constraint_settings A \code{\link{ConstraintSettings}} object providing options 
#' for the computation of individual physicochemical properties.
#' 
#' @slot status Named boolean vector indicating 
#' which of the possible constraints are active (\code{TRUE})
#' and which are not (\code{FALSE}).
#' @slot settings 
#' For \code{ConstraintSettings}, a named list containing the settings for
#' the active constraints.
#' The list may contain the following fields:
#' \describe{
#' \item{primer_coverage:}{The required number of covered template sequences per primer.}
#' \item{primer_length:}{The required lengths of primer sequences.}
#' \item{gc_clamp:}{The desired number of GCs at primer 3' termini.}
#' \item{gc_ratio:}{The desired ratio of GCs in primers 
#'                  in terms of numbers in the interval [0,1].}
#' \item{no_runs:}{The accepted length homopolymer runs in a primer.}
#' \item{no_repeats:}{The accepted length of dinucleotide repeats in a primer.}
#' \item{self_dimerization:}{The lowest acceptable free energy [kcal/mol] for the 
#'                           interaction of a primer with itself. The free energy is that
#'                            of the most stable dimer at 37 degrees Celsius, computed with Primer3's thal.}
#' \item{melting_temp_range:}{The desired melting temperature (Celsius) of primers.
#'                           Melting temperatures are computed with Primer3's nearest-neighbor model.}
#' \item{melting_temp_diff:}{The maximal allowed difference between the melting temperatures (Celsius)
#'                           of primers contained in the same set.}
#' \item{cross_dimerization:}{The lowest acceptable free energy [kcal/mol] for the
#'                            interaction of a primer with another primer. The free energy is that
#'                            of the most stable dimer at 37 degrees Celsius, computed with Primer3's thal.}
#' \item{secondary_structure:}{The lowest acceptable free energy [kcal/mol] for the
#'                             formation of primer secondary structures. The free energy is that of the
#'                             most stable hairpin at 37 degrees Celsius, with the DNA parameters of Primer3's thal.}
#' }
#' 
#' For \code{PCR_Conditions}, a named list with PCR conditions.
#' The following fields are possible: 
#' \describe{
#' \item{\code{use_taq_polymerase}:}{A logical identifying whether you are performing PCR with a Taq polymerase (\code{TRUE}) or not (\code{FALSE}).}
#' \item{\code{annealing_temp}:}{The annealing temperature in Celsius that is to be used for evaluating the
#' constraints defined in the \code{\link{ConstraintSettings}} object.
#' If the annealing temperature field
#' is not provided, a suitable annealing temperature is automatically computed using a rule of thumb (i.e. subtracting 5 from the melting temperature).}
#' \item{\code{Na_concentration}:}{The molar concentration of monovalent sodium ions.}
#' \item{\code{Mg_concentration}:}{The molar concentration of divalent magnesium ions.}
#' \item{\code{K_concentration}:}{The molar concentration of monovalent potassium ions.}
#' \item{\code{Tris_concentration}:}{The molar concentration of the Tris(hydroxymethyl)-aminomethan buffer.}
#' \item{\code{dNTP_concentration} (optional):}{The molar concentration of all dNTPs together, which bind magnesium
#' and so lower its effect on the free energies. Without it, 0.0008 (0.2 mM of each) is assumed. It is 0.8 in the XML, which has mM.}
#' \item{\code{primer_concentration}:}{The molar concentration of the PCR primers.}
#' \item{\code{template_concentration}:}{The molar concentration of the PCR templates.}
#' }
#' 
#' For \code{CoverageConstraints}, a named list with constraint options. Each 
#' list entry should have an entry \code{min} and/or \code{max}
#' in order to indicate the minimal and maximal allowed values,
#' respectively. 
#' The following identifiers can be used as coverage constraints:
#' \describe{
#' \item{\code{annealing_DeltaG}:}{The desired free energies of annealing for putative
#' coverage events between primers and templates, in kcal/mol at 37 degrees
#' Celsius, computed with the thermodynamics code of Primer3 for the primer and
#' its binding site. Typically, one would limit the maximally allowed free
#' energy.}
#' \item{\code{stop_codon}, \code{substitution}:}{No longer have an effect.
#' Where a binding region is expressed, which is the default, a binding event
#' with mismatches counts only if it changes no amino acid. A mismatch that
#' creates a stop codon changes the amino acid and is therefore excluded as
#' well, and no number of stop codons or substitutions can be allowed as
#' in version 1. Declare a region as not expressed with
#' \code{assign_binding_regions} (or set \code{amino_acid_rule} to 0) to
#' count such events; then neither stop codons nor substitutions are checked.}
#' \item{\code{terminal_mismatch_pos}:}{The position relative to 
#' the primer 3' terminal end for which mismatch binding events should be allowed,
#' where the last base in a primer is indicated by position \code{1}.
#' For example, setting the minimal value of \code{terminal_mismatch_pos} 
#' to \code{7} means that only coverage events that do not have a terminal mismatch
#' within the last 6 bases of the primer are allowed. A mismatch at the last
#' base never counts (the default and the least value of 2), as in the design,
#' which uses the same rule.}
#' }
#' 
#' For \code{ConstraintOptions}, a named list with constraint options.
#' The following fields are permissible:
#' \describe{
#' \item{allowed_mismatches:}{The maximal number of allowed mismatches between
#' a primer and a template sequence. If the number of mismatches of a primer
#' with a template exceeds the specified value, the primer is not considered
#' to cover the corresponding template when the coverage is being computed.}
#' \item{amino_acid_rule (optional):}{\code{1}, if absent, or \code{0}. With \code{1}, a binding
#' event with mismatches in an expressed binding region counts only if it changes no
#' amino acid, which includes a new stop codon (see \code{assign_binding_regions}). \code{0} switches the rule off for all
#' templates, so that every event up to \code{allowed_mismatches} counts, as in version 1. Use it to
#' reproduce results of version 1.}
#' \item{allowed_region_definition:}{The definition of the target
#' binding regions that is used for evaluating the coverage.
#' In case that \code{allowed_region_definition} is \code{within}, primers have to lie within the allowed binding region.
#' If \code{allowed_region_definition} is \code{any}, primers only have to overlap with the target binding region.}
#' \item{hexamer_coverage:}{If \code{hexamer_coverage} is set to "active", primers whose 3' hexamer (the last 6 bases) is fully complementary to the corresponding
#' template region are automatically considered to cover the template. 
#' If \code{hexamer_coverage} is set to \code{inactive}, 
#' hexamer complementarity does not guarantee template coverage.}
#' }
#'
#' The following optional fields hold the values of \code{design_primers}.
#' A settings object that lacks a field takes the default in brackets. The
#' free energies are in kcal/mol at 37 degrees Celsius. The free energy
#' cutoff of the coverage is the maximum of the coverage constraint
#' \code{annealing_DeltaG} (default -11), so that design and evaluation use
#' the same cutoff.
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
#' allowed region counts as off-target binding (-9).}
#' \item{weak_coverage:}{The binding quality below which a covered template
#' counts as weakly covered (0.25).}
#' \item{lambda, beta, saturation, mismatch_factor:}{The strictness of the
#' penalty (0.3), the weight of the binding quality (2), the free energy from
#' which the binding quality is 1 (-15) and the factor by which a mismatch
#' lowers it (0.5).}
#' \item{merge_delta:}{How much worse, in units of the tolerance of the penalty,
#' a degenerate primer may be than the worst primer that it merges (0.5).}
#' \item{local_iterations, seed:}{The number of rounds of the local search
#' (100) and the seed of its random choices (1).}
#' \item{set_lambda, set_kappa, set_gamma:}{The weights of the components of
#' the score of a primer set (0.1, 0.25 and 0.25).}
#' }
#'
#' @param x A \code{DesignSettings} object.
#' @param value 
#' An object to be used in one of the setters.
#' For \code{constraints<-} and \code{constraintLimits<-}, a list with constraint settings or boundaries. Each list entry
#' should have a permissible name and consist of at most two
#' values providing the minimal and/or maximal allowed values, which
#' have to be denominated via \code{min} and \code{max}.
#' 
#' For \code{conOptions<-}, a list with constraint options. The permissible
#' fields of the list and their types are documented in the 
#' \code{\link{ConstraintOptions}} class.
#'
#' For \code{cvg_constraints<-}, a list with coverage constraints. Each
#' list entry must have a permissible name and
#' contain a numeric vector with at most two components
#' describing the minimal and/or maximal required values that
#' are to be indicated via \code{min} and \code{max}.
#' The permissible contraint identifiers are documented in the
#' \code{\link{CoverageConstraints}} class.
#' 
#' For \code{PCR<-}, a named list providing PCR conditions 
#' The permissible fields of the list and their types
#' are documented in the \code{\link{PCR_Conditions}} class.
#' @param cores A numeric providing the number of cores to use. The default is \code{NULL}
#' such that half the number of available cores are used.
NULL
