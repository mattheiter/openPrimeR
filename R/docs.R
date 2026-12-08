# Documentation pages that belong to no single function: one file (E9-18).

# ---- Input
#' Input Functionalities.
#'
#' @rdname Input
#' @name Input
#' @description
#' \describe{
#' \item{\code{read_primers}}{Reads one or multiple input files with
#' primer sequences. The input can either be in FASTA or in CSV format.}
#' \item{\code{read_templates}}{Read one or multiple files with template
#' sequences in FASTA or CSV format.}
#' \item{\code{read_settings}}{Loads primer analysis settings from an XML file.}
#' \item{\code{Templates}}{The \code{Templates} class encapsulates a data frame
#' containing the sequencs of the templates, their binding regions,
#' as well as additional information (e.g. template coverage).}
#' \item{\code{Primers}}{The \code{Primers} class encapsulates a data frame
#' representing a set of primers. Objects of this class
#' store all properties associated with a set of primers,
#' for example the results from evaluating the properties
#' of a primer set or from determining its coverage.}
#' }
#' @param fname Character vector providing either a single or multiple
#' paths to FASTA or CSV files.
#' @param fw.id For FASTA input, the identifier for forward primers in the FASTA
#' headers.
#' @param rev.id For FASTA input, the identifier for reverse primers in the
#' FASTA headers.
#' @param merge.ambig Indicates whether similar primers should be merged
#' ("merge") using IUPAC ambiguity codes or whether primers should
#' be disambiguated ("unmerge").
#' By default \code{merge.ambig} is set to "none", leaving primers as they are.
#' @param max.degen A scalar numeric providing the maximum
#' allowed degeneracy for merging primers if
#' \code{merge.ambig} is set to "merge".
#' Degeneracy is defined by the number of disambiguated sequences
#' that are represented by a degenerate primer.
#' @param template.df An object of class \code{Templates}.
#' If \code{template.df} is provided for \code{read_primers} then the primers
#' are checked
#' for restriction sites upon input; otherwhise they are not checked.
#' @param adapter.action The action to be performed when \code{template.df} is
#' provided for identifying adapter sequences.
#' Either "warn" to issue warning about adapter sequences or
#' "rm" to remove identified adapter sequences. The default is "warn".
#' @param sample.name An identifier for the input primers.
#' @param updateProgress A Shiny progress callback function. This is
#' \code{NULL} by default such that no progress is tracked.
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
#' binding sites for forward primers. The default \code{fw.region} is set to
#' the first 30 bases of the templates.
#' @param rev.region The positional interval from the template 3' end specifying
#' the binding sites for reverse primers. The default \code{rev.region}
#' is set to the last 30 bases of the templates.
#' @param gap.char The character in the input file representing gaps.
#' Gaps are automatically removed upon input and the default character is "-".
#' @param run An identifier for the set of template sequences. By default,
#' \code{run} is \code{NULL} and its value is set via \code{template.file}.
#' @param filename Path to a valid XML file containing the
#' primer analysis settings. By default, \code{filename} is set
#' to all settings that are shipped with openPrimeR and the lexicographically
#' first file is loaded.
#' @param frontend Indicates whether settings shall be loaded for the Shiny
#' frontend.
#' In this case no unit conversions for the PCR settings are performed.
#' The default setting is \code{FALSE} such that the correct units are used.
#' @param ... A data frame fulfilling the structural requirements
#' for initializing a \code{Templates} or \code{Primers} object.
NULL

# ---- Output
#' Output Functionalities.
#'
#' @rdname Output
#' @name Output
#' @description
#' \describe{
#' \item{\code{write_primers}}{Writes a set of primers to disk, either as a
#' FASTA or CSV file.}
#' \item{\code{write_settings}}{ Stores primer analysis settings to a file in
#' XML format.}
#' \item{\code{write_templates}}{Stores a set of templates as a FASTA or CSV
#' file.}
#' \item{\code{create_report}}{Creates a PDF report for analyzed primer sets.}
#' \item{\code{create_coverage_xls}}{Creation of an XLS spreadsheet
#' providing an overview of the covered
#' template sequences for each primer. Each cell in the spreadsheet
#' indicates a coverage event between a primer and template using
#' color codes. Identified coverage events are indicated by green, while
#' primer-template pairs without coverage are indicated by red.
#' In case that a primer binding condition (see
#' \code{\link{CoverageConstraints}})
#' was active when computing the coverage, the numeric value of the
#' coverage condition is annotated for each cell.}
#' }
#'
#' @param primer.df An object of class \code{Primers}.
#' @param fname The path to the output file.
#' @param ftype A character vector giving the type of the file.
#' This can either be "FASTA" or "CSV" (default: "FASTA").
#' @param template.df An object of class \code{Templates}.
#' @param settings A \code{DesignSettings} object to be stored to disk.
#' @param primers To create a report for a single primer set, please provide
#' an evaluated \code{Primers} object.
#' For creating a report comparing multiple primer sets, please provide
#' a list of \code{Primers} objects.
#' @param templates If \code{primers} is a \code{Primers} object,
#' \code{templates} should be a \code{Templates} object.
#' If \code{primers} is a list of \code{Primers} objects, \code{templates}
#' should be a list of \code{Templates} objects of the same length as
#' \code{primers}.
#' @param sample.name An identifier for your analysis. By default (
#' \code{NULL}), the sample identifier is selected from the
#' \code{Run} column of the input templates.
#' @param used.settings A named list (with fields \code{fw} and \code{rev})
#' containing the settings
#' for designing forward/reverse primers. By default (\code{NULL}),
#' the settings used for the design are not shown in the report.
#' @param ... \code{required.cvg} (optional, default: 1), the desired coverage
#' ratio if \code{primers} is a single primer set.
NULL


# ---- Plots
#' Plotting Functions.
#'
#' @rdname Plots
#' @name Plots
#' @description
#' \describe{
#' \item{\code{plot_cvg_vs_set_size}}{Plots the coverage ratios of the input
#' primer sets
#' against the size of the sets.}
#' \item{\code{plot_penalty_vs_set_size}}{(Deprecated) Plots the penalties of
#' the input primer sets
#' against the number of primers contained in each set.
#' The penalties are computed using \code{\link{score_primers}}
#' where more information is provided on how to set \code{alpha}.}
#' \item{\code{plot_primer_subsets}}{(Deprecated) Visualizes the coverage of
#' optimized primer subsets.}
#' \item{\code{plot_primer}}{Visualizes the binding positions of every primer
#' relative to
#' the target binding region in the corresponding template sequences.}
#' \item{\code{plot_template_cvg}}{Creates a bar plot visualizing the covered
#' templates.}
#' \item{\code{plot_primer_cvg}}{(Deprecated) Shows which groups of templates
#' are covered by individual primers.}
#' \item{\code{plot_constraint}}{Shows the distribution of the primer
#' properties.
#' The current constraint settings are indicated with dashed lines.}
#' \item{\code{plot_constraint_fulfillment}}{(Deprecated) Visualizes which
#' primers pass the constraints
#' and which primers break the constraints}
#' \item{\code{plot_cvg_constraints}}{(Deprecated) Plots the distribution of the
#' coverage constraint values.}
#' \item{\code{plot_constraint_deviation}}{(Deprecated) Plots the deviation of
#' primer properties from the target ranges.}
#' \item{\code{plot_primer_binding_regions}}{Visualizes the number of binding
#' events of the primers
#' with respect to the allowed binding regions in the templates.}
#' \item{\code{plot_conservation}}{Plots the template sequence conservation
#' (range [0,1]) according to
#' the Shannon entropy of the sequences.}
#' }
#'
#' @param primer.df An object of class \code{Primers} containing
#' primers with evaluated primer coverage.
#' @param template.df An object of class \code{Templates} containing the
#' template sequences.
#' @param primer.data List with objects of class \code{Primers} containing
#' the primer sets that are to be compared.
#' @param primer.subsets A list with optimal primer subsets, each of class
#' \code{Primers}. The \code{k}-th list entry should correspond to an object of
#' class \code{Primers}
#' representing the primer subset of size \code{k} whose coverage ratio
#' is the largest among all possible subsets of size \code{k}.
#' @param template.data List with objects of class \code{Templates} containing
#' the templates corresponding to \code{primer.data}.
#' @param primers Either a single \code{Primers} object with evaluated primer
#' coverage
#' or a list containing such \code{Primers} objects.
#' @param templates If \code{primers} is a \code{Primers} object,
#' \code{templates} should be a \code{Templates} object.
#' If \code{primers} is a list, then \code{templates} should be a list of
#' \code{Templates} objects.
#' @param per.mismatch A logical specifying whether the visualization should be
#' stratified
#' according to the allowed number of mismatches. By default,
#' \code{per.mismatch} is set to \code{FALSE} such that the overall coverage
#' is plotted.
#' @param settings An object of class \code{DesignSettings} containing
#' the constraints to be considered.
#' @param active.constraints A character vector containing the identifiers
#' to be considered for plotting. By default, \code{active.constraints} is
#' \code{NULL} such that all computed constraints found in \code{settings} are
#' plotted.
#' @param show.labels Whether the identifiers of the primer sets
#' should be annotated in the plot. The default is \code{TRUE}.
#' @param highlight.set A character vector providing the identifiers
#' of primer sets to highlight. By default, \code{highlight.set} is \code{NULL}
#' such that no highlighting takes place.
#' @param alpha A numeric in the range [0,1] defining the trade-off between
#' the maximal deviation of a constraint (large \code{alpha}) and
#' all constraint deviations (large \code{alpha}).
#' By default, \code{alpha} is set to 0 such that the absolute
#' deviation across all constraints is considered.
#' @param required.cvg The required coverage ratio.
#' The default is 100\%; this value is plotted as a horizontal line.
#' @param identifier Identifiers of primers that are to be considered.
#' If \code{identifier} is set to \code{NULL} (the default), all primers are
#' considered.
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
#' @param direction The directionality of primers to be plotted. This can either
#' be "both" to plot primers of both directions (the default), "fw" to plot
#' only forward primers, or "rev" to plot only reverse primers.
#' @param plot.p.vals An optional logical argument indicating whether
#' p-values computed via \code{\link{primer_significance}} should be annotated
#' in the plot. The default is \code{FALSE}.
#' @param group Optional identifiers of template groups for which binding events
#' should
#' be determined. By default, \code{group} is set to \code{NULL} such that
#' all templates are considered.
#' @param entropy.df A data frame with entropies.
#' Each row gives the entropies of a group of related template
#' sequences for all columns of the alignment.
#' @param alignments A list with \code{DNABin} alignment objects
#' corresponding to the groups (rows) in the alignment.
#' @param gap.char The gap char in the alignments. By default,
#' \code{gap.char} is set to "-".
NULL


# ---- PrimerDesign
#' Primer Design Functionalities.
#'
#' @rdname PrimerDesign
#' @name PrimerDesign
#'
#' @description
#' \describe{
#' \item{\code{design_primers}}{Designs a primer set maximizing the number
#' of covered templates using the smallest possible number of primers.
#' The design aims at a coverage ratio of \code{required.cvg}. It does not
#' relax constraints: candidates beyond the limits of the settings are
#' rejected, and if the target cannot be reached, the best set is returned with
#' a report.}
#' \item{\code{get_initial_primers}}{Creates a set of primer candidates
#' based on the input template sequences. This set of primers can
#' be used to create custom primer design algorithms.}
#' }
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
#' @param init.algo The algorithm to be used for initializing primers.
#' There is one workflow, whatever the value: primers are the substrings of the
#' allowed binding regions of the
#' input template sequences, and degenerate primers (at most \code{max.degen}
#' variants) are merged from
#' similar substrings where that covers more templates. \code{"naive"} and
#' \code{"tree"} are accepted
#' for compatibility; \code{"tree"} gives a message and does not use MAFFT.
#' @param opti.algo The algorithm to be used for solving the primer set covering
#' problem.
#' A greedy algorithm solves the set cover problem. \code{"ILP"} is deprecated
#' and also uses the greedy algorithm. The default \code{opti.algo} is "Greedy".
#' @param required.cvg The desired ratio of of covered template sequences.
#' If the target coverage ratio cannot be reached, the best set that was found
#' is returned together with a report; no constraint is relaxed.
#' The default \code{required.cvg} is set to 1, indicating that 100\% of the
#' templates are to be covered.
#' @param timeout Seconds after which \code{design_primers} stops with an error.
#' It is checked between the steps and within the long computations of a step,
#' so a call can end somewhat later.
#' The default is \code{Inf}, which does not limit the runtime.
#' @param max.degen The maximal degeneracy of primer candidates, that is the
#' number of
#' variants of an ambiguous primer. The default setting is \code{16}, which
#' means
#' that at most 4 maximally degenerate positions are allowed per primer.
#' @param conservation No longer used; kept for compatibility.
#' @param cluster.mismatches Windows of the binding regions within this many
#' mismatches of each
#' other are merged into degenerate candidates (0 to 4, default \code{2});
#' \code{-1} gives the plain
#' windows only. The merged primer has no degenerate last base.
#' @param sample.name An identifier for the primer design task. The default
#' setting is
#' \code{NULL}, which means that the run identifier provided in
#' \code{template.df} is used.
#' @param cur.results.loc Directory for storing the results of the primer design
#' procedure.
#' The default setting is \code{NULL} such that no output is stored.
#' @param primer.df An optional \code{Primers} object. If an evaluated
#' \code{primer.df} is provided,
#' the primer design procedure only optimizes \code{primer.df} and does not
#' perform
#' the initialization and filtering steps. The default is \code{NULL} such that
#' primers are initialized and filtered from scratch.
#' @param updateProgress Shiny progress callback function. The default is
#' \code{NULL}
#' such that no progress is logged.
#' @param sample Character vector providing an identifier for the templates.
#' @param primer.lengths Numeric vector of length 2 providing the
#' minimal and maximal allowed lengths for generated primers.
#' @param allowed.region.definition A character vector providing the definition
#' of region where primers are to be constructed.
#' If \code{allowed.region.definition} is "within", constructed primers lie
#' within the allowed binding region.
#' If \code{allowed.region.definition} is "any", primers overlap with the
#' allowed binding region.
#' The default is "within".
#'
#' @note Some constraints can only be computed if additional software is
#' installed,
#' please see the documentation of \code{\link{DesignSettings}} for more
#' information.
NULL

# ---- PrimerEvaluation
#' Primer Evaluation.
#'
#' @rdname PrimerEval
#' @name PrimerEval
#'
#' @description
#' \describe{
#' \item{\code{check_constraints}}{Determines whether a set of primers
#' fulfills the constraints on the properties of the primers.}
#' \item{\code{check_restriction_sites}}{Checks a set of primers
#' for the presence of restriction sites.
#' To reduce the number of possible restriction sites,
#' only unambiguous restriction sites are taken into account and
#' only common (typically used) restriction sites are checked if a common
#' restriction site can be found in a sequence.}
#' \item{\code{filter_primers}}{Filters a primer set according to
#' the specified constraints such that all primers
#' that do not fulfill the constraints are removed from the primer set.}
#' \item{\code{primer_significance}}{(Deprecated) Uses Fisher's exact test to
#' determine
#' the significance of a primer set according to its ratio of fulfilled
#' constraints.}
#' \item{\code{subset_primer_set}}{Determines subsets of the input primer set
#' that are optimal with regard to the number of covered template sequences.}
#' }
#'
#' @param primer.df A \code{Primers} object containing the primers
#' whose properties are to be checked.
#' @param template.df A \code{Templates} object containing the
#' template sequences corresponding to \code{primer.df}.
#' @param settings A \code{DesignSettings} object containing the
#' constraints that are to be considered.
#' @param active.constraints A subset of the constraint identifiers
#' provided by \code{settings} that are to be checked
#' for fulfillment. By default \code{active.constraints} is \code{NULL} such
#' that
#' all constraints found in \code{settings} are evaluated. Otherwise,
#' only the constraints specified via \code{active.constraints}
#' that are available in \code{settings} are considered.
#' @param to.compute.constraints Constraints that are to be computed.
#' By default, \code{to.compute.constraints} is set to \code{NULL} such that
#' all \code{active.constraints} are computed. If \code{to.compute.constraints}
#' is a subset of \code{active.constraints}, all constraints specified
#' via \code{active.constraints} are evaluated for fulfillment,
#' but only the constraints in \code{to.compute.constraints} are newly
#' calculated.
#' @param for.shiny Whether the output of the function shall be
#' formatted as HTML. The default setting is \code{FALSE}.
#' @param updateProgress Progress callback function for shiny. The defaut is
#' \code{NULL} meaning that no progress is monitored via the Shiny interface.
#' @param score Whether to compute the score of the whole set, as
#' \code{design_primers} reports it for a design (coverage, penalty of the
#' primers, binding quality and the worst cross dimer and off-target site). It
#' takes more time and is off by default. The size term of the score needs the
#' lower bound of a design and is not part of it for a given set.
#' @return \code{check_constraints} returns a \code{Primers} object
#' that is augmented with columns providing the results for the evaluated
#' constraints. The attribute \code{evaluation} holds the tables of the
#' evaluation (read them with \code{\link{evaluation}}; subsetting the primers
#' removes it). With \code{score = TRUE}, the attribute \code{score} holds the
#' score of the set: a list with the \code{score} (0 to 100), its
#' \code{components} and the points \code{lost} to each of them.
#' The \code{constraints_passed} column indicates whether all
#' \code{active.constraints} were fulfilled.
#' The \code{EVAL_*} columns indicate the fulfillment of primer-specific
#' constraints.
#' The \code{T_EVAL_*} columns indicate the fulfillment of template-specific
#' (e.g. coverage-based) constraints.
#' For the coverage computations, columns prefixed by \code{Basic_},
#' indicate the results from string matching, while all other results
#' (e.g. \code{primer_coverage}) indicate the expected coverage
#' after applying the coverage constraints specified in \code{settings}.
#' Columns prefixed by \code{Off_} indicate off-target binding results.
#' @param adapter.action The action to be performed when adapter sequences
#' are found. Either "warn" to issue a warning about adapter sequences or
#' "rm" to remove identified adapter sequences. Currently, only
#' the default setting ("warn") is supported.
#' @param selected Names of restriction sites that are to be checked.
#' By default \code{selected} is \code{NULL} in which case all REBASE
#' restriction sites are taken into account.
#' @param only.confident.calls Whether only confident calls
#' of restriction sites are returned.
#' All restriction site call is considered \emph{confident} if the restriction
#' site
#' is located in a region that does not match the template sequences.
#' Note that this classification requires that the provided primers
#' are somehow complementary to the provided templates.
#' In contrast, non-confident restriction site calls are
#' based solely on the primer sequences and do not take the templates
#' into account, resulting in more false positive calls of restriction sites.
#' @param set.name An identifier for the input primers. If \code{NULL},
#' the run identifier is used.
#' @param k The spacing between generated primer subset sizes. By default,
#' \code{k} is set to 1 such that all primer subsets are constructed.
#' @param groups The identifiers of template groups according to which
#' coverage should be determined. By default, \code{groups} is set to
#' \code{NULL} such that all all covered templates are considered.
#' @param identifier An identifier for storing the primer set. By default,
#' \code{identifier} is set to  \code{NULL}.
#' @param cur.results.loc Directory for storing the results. By default,
#' \code{cur.results.loc} is set to \code{NULL}, which means that
#' no results are stored.
#'
#' @note Please note that some constraint computations
#' may require the installation of additional programs; for more information
#' please view the documentation of \code{\link{DesignSettings}}.
NULL


# ---- SettingsDoc
#' Settings Functionalities.
#'
#' @rdname Settings
#' @name Settings
#' @description
#' \describe{
#' \item{\code{DesignSettings}}{The \code{DesignSettings} class encapsulates all
#' settings
#' for designing and evaluating primer sets.
#' Upon loading an XML file, the \code{DesignSettings} class checks whether
#' the defined constraints can be applied by identifying whether
#' the requirements for external programs are fulfilled.
#' If the requirements are not fulfilled, the affected constraints
#' are removed from the loaded \code{DesignSettings} object
#' and a warning is issued.
#' The loaded constraints are automatically ordered according to
#' the option \code{openPrimeR.constraint_order} such that
#' the runtime of the \code{\link{design_primers}} and
#' \code{\link{filter_primers}}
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
#' \item{\code{constraintLimits}}{Gets the constraint limits that are defined in
#' the provided
#' \code{DesignSettings} object.}
#' \item{\code{constraintLimits<-}}{Sets the constraint limits of the provided
#' \code{DesignSettings} object.}
#' \item{\code{PCR}}{Gets the PCR conditions that are defined in the provided
#' \code{DesignSettings} object.}
#' \item{\code{PCR<-}}{Sets the PCR conditions that are defined in the provided
#' \code{DesignSettings} object.}
#' \item{\code{ConstraintSettings}}{The \code{ConstraintSettings} class
#' encapsulates the constraints
#' on the physicochemical properties of primers.}
#' \item{\code{CoverageConstraints}}{The \code{CoverageConstraints} class
#' encapsulates the conditions
#' under which the coverage of primers is evaluated.}
#' \item{\code{PCR_Conditions}}{The \code{PCR_Conditions} class encapsulates the
#' PCR conditions
#' for the computation of primer properties.}
#' \item{\code{ConstraintOptions}}{The \code{ConstraintOptions} class
#' encapsulates the options
#' for constraint computations.}
#' \item{\code{parallel_setup}}{Registers the specified number of cores
#' with the parallel backend and sets the number of threads of the native
#' computations.}
#' }
#' @slot Input_Constraints A \code{\link{ConstraintSettings}} object specifying
#' the
#' desired target value ranges for primer properties.
#' @slot Input_Constraint_Boundaries A \code{\link{ConstraintSettings}} object
#' specifying
#' the limits beyond which a primer candidate is rejected during the primer
#' design procedure.
#' This slot may contain the same fields as the \code{Input_Constraints} slot,
#' but the specified desired ranges should be at least as general as
#' those specified in the \code{Input_Constraints} slot.
#' @slot Coverage_Constraints A \code{\link{CoverageConstraints}} object
#' specifying
#' the constraints for computing the primer coverage.
#' @slot PCR_conditions A \code{\link{PCR_Conditions}} object specifying the
#' PCR-related settings.
#' @slot constraint_settings A \code{\link{ConstraintSettings}} object providing
#' options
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
#' }
#'
#' For \code{PCR_Conditions}, a named list with PCR conditions.
#' The following fields are possible:
#' \describe{
#' \item{\code{use_taq_polymerase}:}{A logical identifying whether you are
#' performing PCR with a Taq polymerase (\code{TRUE}) or not (\code{FALSE}).}
#' \item{\code{annealing_temp}:}{The annealing temperature in Celsius that is to
#' be used for evaluating the
#' constraints defined in the \code{\link{ConstraintSettings}} object.
#' If the annealing temperature field
#' is not provided, a suitable annealing temperature is automatically computed
#' using a rule of thumb (i.e. subtracting 5 from the melting temperature).}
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
#' \item{\code{primer_concentration}:}{The molar concentration of the PCR
#' primers.}
#' \item{\code{template_concentration}:}{The molar concentration of the PCR
#' templates.}
#' }
#'
#' For \code{CoverageConstraints}, a named list with constraint options. Each
#' list entry should have an entry \code{min} and/or \code{max}
#' in order to indicate the minimal and maximal allowed values,
#' respectively.
#' The following identifiers can be used as coverage constraints:
#' \describe{
#' \item{\code{annealing_DeltaG}:}{The desired free energies of annealing for
#' putative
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
#' For \code{constraints<-} and \code{constraintLimits<-}, a list with
#' constraint settings or boundaries. Each list entry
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
#' @param cores A numeric providing the number of cores to use. The default is
#' \code{NULL}
#' such that half the number of available cores are used.
NULL

# ---- TemplatesDoc
#' Template Functionalities.
#'
#' @rdname TemplatesFunctions
#' @name TemplatesFunctions
#'
#' @description
#' \describe{
#' \item{\code{adjust_binding_regions}}{Adjusts the existing annotation
#' of binding regions by specifying
#' a new binding interval relative to the existing binding region.}
#' \item{\code{assign_binding_regions}}{Assigns the primer target binding
#' regions to a set of template sequences.}
#' \item{\code{update_template_cvg}}{Annotates the template coverage.}
#' \item{\code{select_regions_by_conservation}}{Computes Shannon entropy
#' for the defined binding regions and determines the most conserved regions.}
#' }
#'
#' @param region.fw Interval of new binding regions relative to the forward
#' binding region defined in \code{template.df}.
#' @param region.rev Interval of new binding regions relative to the reverse
#' binding region defined in \code{template.df}
#' @param template.df An object of class \code{Templates}.
#' @param fw Binding regions for forward primers. Either a numeric interval
#' indicating a uniform
#' binding range relative to the template 5' end or a path to a FASTA file
#' providing
#' binding sequences for every template. If \code{fw} is missing, only
#' \code{rev} is considered.
#' @param rev Binding regions for reverse primers. Either a numeric interval
#' indicating a uniform
#' binding range relative to the template 3' end or the path to a FASTA file
#' providing
#' binding sequences for every template. If \code{rev} is missing,
#' only \code{fw} is considered.
#' @param optimize.region Not supported: binding regions are not adjusted to
#' secondary structures of the templates, and \code{TRUE} is an error.
#' @param primer.length Not used.
#' @param gap.char The character in the input file representing gaps.
#' @param primer.df An object of class \code{Primers} containing
#' primers with annotated coverage that are to be used to update
#' the template coverage in \code{template.df}.
#' @param mode.directionality The directionality of primers/templates.
#' @param win.len The extent of the desired primer binding region.
#' This should be smaller than the \code{allowed.region}. The default is 30.
#' @param by.group Shall the determination of binding regions be stratified
#' according to the groups defined in \code{template.df}. By default,
#' this is set to \code{TRUE}.
NULL
