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
#' @param updateProgress Deprecated: a progress callback of the Shiny frontend,
#' which is no longer maintained. \code{NULL} by default.
#' @param direction For a FASTA file whose primers all have the same direction:
#' \code{"fw"} or \code{"rev"}. The names need no direction tags then.
#' \code{NULL} (default) reads the directions from the names.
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
#' binding sites for forward primers, for example \code{c(1, 30)}. By default
#' (\code{NULL}) no region is set: where the primers may bind follows from what
#' is to be expressed, see \code{\link{assign_binding_regions}}.
#' @param rev.region The positional interval from the template 3' end specifying
#' the binding sites for reverse primers (\code{c(1, 30)} are the last 30
#' bases). By default (\code{NULL}) no region is set.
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
#' FASTA or CSV file, or as a compact table for ordering.}
#' \item{\code{write_settings}}{ Stores primer analysis settings to a file in
#' XML format.}
#' \item{\code{write_templates}}{Stores a set of templates as a FASTA or CSV
#' file.}
#' \item{\code{create_report}}{Creates a HTML report for analyzed primer sets.}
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
#' @param ftype The format of the file, \code{"FASTA"} or \code{"CSV"}. By
#' default (\code{NULL}) it follows from the file name: a name that ends in
#' \code{.csv} is written as CSV, every other one as FASTA.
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
#' \code{primers}, or one \code{Templates} object for all sets. The names of
#' the list label the sets (else their \code{Run}).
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
#' \item{\code{plot_primer_subsets}}{Visualizes the coverage of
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
#' \item{\code{plot_constraint_fulfillment}}{Visualizes which
#' primers pass the constraints and which break them, with the distance past
#' the limit for failed ones. For a list of primer sets, it shows the share of
#' primers that pass each constraint in every set. The column "Amplifies
#' templates" is the constraint \code{primer_coverage}: a primer passes if it
#' covers at least the required number of templates (\code{min}, by default 1,
#' i.e. any template).}
#' \item{\code{plot_cvg_constraints}}{(Deprecated) Plots the distribution of the
#' coverage constraint values.}
#' \item{\code{plot_constraint_deviation}}{(Deprecated) Plots the deviation of
#' primer properties from the target ranges.}
#' \item{\code{plot_primer_binding_regions}}{Visualizes the number of binding
#' sites of all primers along the templates (positions start at 1), with the
#' allowed binding region and the extension side of it marked. Forward and
#' reverse primers have a panel each.}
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
#' the templates corresponding to \code{primer.data}, or one \code{Templates}
#' object for all sets.
#' @param primers Either a single \code{Primers} object with evaluated primer
#' coverage
#' or a list containing such \code{Primers} objects.
#' @param templates If \code{primers} is a \code{Primers} object,
#' \code{templates} should be a \code{Templates} object.
#' If \code{primers} is a list, then \code{templates} should be a list of
#' \code{Templates} objects, or one \code{Templates} object for all sets. The
#' names of the list label the sets (else their \code{Run}).
#' @param per.mismatch (Deprecated) A logical specifying whether the
#' visualization should be stratified according to the allowed number of
#' mismatches. By default, \code{per.mismatch} is set to \code{FALSE} such that
#' the overall coverage is plotted. Use \code{identity = TRUE} of
#' \code{plot_template_cvg} to mark the coverage without mismatches.
#' @param settings An object of class \code{DesignSettings} containing
#' the constraints to be considered.
#' The path or the name of a settings file works too; without settings, the
#' stored configuration of \code{setup_wizard} or else the settings shipped with
#' the package are used, and a message says which.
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
#' @param cluster.mismatches Windows of the binding regions within this many
#' mismatches of each
#' other are merged into degenerate candidates (0 to 4, default \code{2});
#' \code{-1} gives the plain
#' windows only. The merged primer has no degenerate last base.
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
#' The path or the name of a settings file works too; without settings, the
#' stored configuration of \code{setup_wizard} or else the settings shipped with
#' the package are used, and a message says which.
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
#' @param updateProgress Deprecated: a progress callback of the Shiny frontend,
#' which is no longer maintained. \code{NULL} by default.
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
#' Whether each constraint is fulfilled is in \code{\link{constraint_values}}
#' (the \code{EVAL_*} columns of version 1 come back with
#' \code{v1.columns = TRUE}, which is deprecated).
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
#' @param cur.results.loc Deprecated: no results are stored.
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
#' \code{DesignSettings} object. The concentrations are in mol/l (1.5 mM is
#' \code{0.0015}, 200 nM is \code{2e-7}), the annealing temperature in
#' degrees Celsius. A value outside the usual range gives a warning that
#' names the unit.}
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
#' The free energies that are reported stay at 37 degrees Celsius.}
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
#' \item{exact_binding_energy:}{\code{TRUE} (the default) takes the free
#' energy of a binding site as thal finds it, with loops and bulges of up to
#' 30 bases. \code{FALSE} limits them to 10 bases, which makes the coverage
#' calculation of a design about 20\% faster (1,500 templates: 26 s instead of
#' 21 s), and raises the energy of the few sites whose best structure has a
#' longer loop: on sites of 18 to 30 bases with up to 12 mismatches, 0.13\% of
#' the sites that pass a gate of -9 kcal/mol no longer do. Set it to
#' \code{FALSE} if the run time of a design with many templates is
#' prohibitive; designs with and without it differ slightly at the boundary of
#' the gate.}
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

# ---- AnalysisStats
#' Primer Analysis Statistics.
#'
#' @rdname AnalysisStats
#' @name AnalysisStats
#'
#' @description
#' \describe{
#' \item{\code{get_cvg_ratio}}{Determines the ratio of template sequences
#' that are covered by the evaluated input primers. The ratio
#' is in the interval [0,1] where 0 indicates 0\% coverage (no templates
#' covered) and 1 indicates 100\% coverage (all templates covered).}
#' \item{\code{get_cvg_stats}}{Retrieve statistics on covered templates,
#' either for a single or multiple primer sets.}
#' \item{\code{get_cvg_stats_primer}}{Creates a table summarizing the
#' coverage events of individual primers.}
#' \item{\code{get_comparison_table}}{Creates an overview of the
#' properties of multiple primer sets by providing
#' the inter-quartile range of primer properties in bracket notation.}
#' }
#'
#' @param primer.df A \code{Primers} object containing the primers.
#' @param template.df A \code{Templates} object containing
#' the template sequences corresponding to \code{primer.df}.
#' @param allowed.mismatches The number of allowed mismatches
#' for determining the coverage of the templates. By default,
#' all annotated coverage events are considered.
#' @param mode.directionality If \code{mode.directionality} is provided,
#' the coverage of templates is computed for a specific direction of primers.
#' Either "fw" (forward coverage only), "rev" (reverse coverage only), or "both"
#' for both directions. By default, \code{mode.directionality} is \code{NULL}
#' such that the directionality of the primers is determined automatically.
#' @param as.char Whether the coverage ratio should
#' be outputted as a percentage-formatted character vector. By default,
#' \code{as.char} is set to \code{FALSE} such that a numeric is returned.
#' @param primers To retrieve statistics for a single primer set,
#' please provide an object of class \code{Primers} containing a set of
#' evaluated primers.
#' To retrieve statistics for multiple primer sets, pelase provide
#' a list with evaluated \code{Primers} objects.
#' @param templates If \code{primers} is an object of class \code{Primers},
#' please provide an object of class \code{Templates} containing the
#' template sequences targeted by \code{primers}. If \code{primers} is a list,
#' \code{templates} should be a list of \code{Template} objects, or one
#' \code{Templates} object for all sets. The names of the list label the sets
#' (else their \code{Run}). Both orders of \code{templates} and \code{primers}
#' work, as the classes tell them apart.
#' @param for.viewing Whether the table should be formatted
#' to be human-readable. By default, \code{for.viewing} is \code{FALSE}.
#' @param total.percentages Whether group coverage percentages
#' should be computed in relation to the total number of template sequences
#' or in relation to the number of templates belonging to a specific group.
#' By default, \code{total.percentages} is \code{FALSE} suc that the
#' percentages are group-specific.
#' @param cvg.definition If \code{cvg.definition} is set to
#' "constrained", the statistics for the expected
#' coverage (after applying the coverage constraints) are retrieved.
#' The value "basic" (string matching without the coverage constraints) is
#' deprecated and gives the same as "constrained".
#' @param sample.name Either a single identifier or a character vector
#' of identifiers for every
#' \code{Templates} object in \code{templates}.
#' By default, \code{sample.name} is \code{NULL} such that the
#' \code{Run} annotations in the provided \code{Templates} objects are used.
NULL

# ---- Comparison
#' @rdname Data
#' @name Data
#' @usage data(Comparison)
#'
#' @aliases primer.data template.data Comparison
#'
#' @references IMGT®, the international ImMunoGeneTics information system®
#'   http://www.imgt.org (founder and director: Marie-Paule Lefranc,
#'   Montpellier, France).
#' @examples
#'
#' # Load the comparison data
#' data(Comparison)
#' primer.data <- Comparison$primers
#' template.data <- Comparison$templates
#' settings <- Comparison$settings
#' # Explore the first entry of the primer and template data:
#' primer.data[[1]]
#' template.data[[1]]
#' # Summarize the primer properties:
#' get_comparison_table(template.data, primer.data)
NULL

# ---- Data
#' Data Sets.
#'
#' @rdname Data
#' @name Data
#' @docType data
#' @keywords datasets
#' @description
#' \describe{
#' \item{\code{Ippolito}}{IGHV primer data from Ippolito et al.}
#' \item{\code{Tiller}}{IGHV primer data from Tiller et al.}
#' \item{\code{Comparison}}{Primer sets targeting the
#' functional human IGH immunoglobulin
#' genes, gathered from IMGT and the literature.}
#' \item{\code{RefCoverage}}{Experimental results of multiplex PCR.}
#' }
#' Each data set is one list with the name of the data set:
#' \code{Ippolito$primers}, \code{Ippolito$templates} and
#' \code{Ippolito$settings} (the same for \code{Tiller} and \code{Comparison},
#' where \code{primers} and \code{templates} are lists of sets);
#' \code{RefCoverage$primers} and \code{RefCoverage$results}.
#'
#' @section Old object names (deprecated):
#' The data sets also create the objects that version 1 had:
#' \code{primer.df}, \code{template.df} and \code{settings} (\code{Ippolito}),
#' \code{tiller.primer.df}, \code{tiller.template.df} and
#' \code{tiller.settings} (\code{Tiller}), \code{primer.data},
#' \code{template.data} and \code{settings} (\code{Comparison}), and
#' \code{ref.data} and \code{primer.data} (\code{RefCoverage}). They are
#' deprecated in openPrimeR 2.0.0 and removed in a later release (a data set
#' cannot warn when it is loaded). Several of them have the same name, so
#' loading one replaces the objects of another and your own: use the object
#' named like the data set. See \code{help("openPrimeR-deprecated")}.
#'
#' @format The data sets hold inputs only: primers, templates and settings,
#' without results. Evaluate them with \code{check_constraints} to get the
#' coverage and the properties of the primers. The results that version 1 stored
#' with them are gone.
#'
#' For the \code{RefCoverage} data set, \code{RefCoverage$results} holds the
#' experimental result of 940 pairs of 20 individual forward primers (from
#' Tiller et al. and designed by openPrimeR) and 47 IGHV templates: the column
#' \code{Experimental_Coverage} says whether the template was amplified.
#' \code{RefCoverage$primers} holds the primers and templates of the two sets.
#' The properties that version 1 computed for the experiment are not stored any
#' more.
#'
#' The allowed region of the forward primers in the templates of the
#' \code{Ippolito}, \code{Tiller} and \code{Comparison} data sets is the leader
#' and the first framework region (25 codons in the IMGT numbering), since the
#' published primers bind there. Use \code{assign_binding_regions} to change it,
#' for example to the leader alone.
#'
#' For the \code{Ippolito} data set, \code{primers} is a \code{Primers}
#' object with the set of primers from Ippolito et al., \code{templates} a
#' \code{Templates} object with functional, human IGHV templates and
#' \code{settings} the \code{DesignSettings} that were used for the analysis.
#'
#' For the \code{Comparison} data set, \code{primers} and \code{templates} are
#' lists of \code{Primers} and \code{Templates} objects, respectively.
#'
#' For the \code{Tiller} data set, \code{primers} is a \code{Primers} object,
#' \code{templates} the corresponding \code{Templates} object, and
#' \code{settings} the \code{DesignSettings} object that was used for
#' evaluating the primers.
NULL

# ---- Ippolito
#' @rdname Data
#' @name Data
#'
#' @usage data(Ippolito)
#'
#' @aliases template.df primer.df settings Ippolito
#'
#' @references Ippolito GC, Hoi KH, Reddy ST, Carroll SM, Ge X, Rogosch T,
#' Zemlin M, Shultz LD, Ellington AD, VanDenBerg CL, Georgiou G. 2012.
#' Antibody Repertoires in Humanized NOD-scid-IL2R gamma null Mice and Human B
#' Cells Reveals Human-Like Diversification and Tolerance Checkpoints
#' in the Mouse. PLoS One 7:e35497.
#' @examples
#'
#' # Load the data from Ippolito et al.
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' Ippolito$primers
#' Ippolito$templates
#' constraints(Ippolito$settings)
NULL

# ---- RefCoverage
#' @rdname Data
#' @name RefCoverage
#' @usage data(RefCoverage)
#'
#'
#' @aliases ref.data RefCoverage
#'
#' @examples
#'
#' # Load experimental PCR results
#' data(RefCoverage)
#' head(RefCoverage$results)
NULL

# ---- Tiller
#' @rdname Data
#' @name Data
#'
#' @usage data(Tiller)
#'
#' @aliases Tiller tiller.template.df tiller.primer.df tiller.settings
#'
#' @references Tiller, Thomas, et al. "Efficient generation of monoclonal
#'   antibodies from single human B cells by single cell RT-PCR and expression
#'   vector cloning." Journal of immunological methods 329.1 (2008): 112-124.
#' @examples
#'
#' # Load the data from Tiller et al.
#' data(Tiller)
#' Tiller$primers
#' Tiller$templates
#' constraints(Tiller$settings)
NULL

# ---- Scoring
#' Scoring Functions.
#'
#' @rdname Scoring
#' @name Scoring
#'
#' @description
#' \describe{
#' \item{\code{score_degen}}{Determines the degeneration score of a sequence.}
#' \item{\code{score_conservation}}{Determines the sequence conservation
#' scores of a set of templates using Shannon entropy.}
#' \item{\code{score_primers}}{Computes scores for a set of primers
#' based on the deviations of the primers from the constraints.}
#' }
#'
#' @param seq A list of vectors containing individual characters of a nucleotide
#'   sequence.
#' @param gap.char The gap character in the sequences.
#' The default is "-".
#' @param template.df A \code{Templates} object providing the set of templates.
#' @param win.len The size of a window for evaluating conservation.
#' The default window size is set to 30.
#' @param by.group Whether the determination of binding regions
#' should be stratified according to the groups defined in \code{template.df}.
#' The default is \code{TRUE}.
#' @param primer.df A \code{Primers} object containing the primers.
#' @param settings A \code{DesignSettings} object containing the
#' analysis settings.
#' The path or the name of a settings file works too; without settings, the
#' stored configuration of \code{setup_wizard} or else the settings shipped with
#' the package are used, and a message says which.
#' @param active.constraints A character vector of constraint identifiers
#' that are considered for scoring the primers.
#' @param alpha A numeric that is used to determine the trade-off
#' between the impact of the maximal observed deviation and the total
#' deviation. At its default \code{alpha} is set to 0.5 such that
#' the maximal deviation and the total deviation have an equal weight
#' when computing the penalties.
NULL

# ---- openPrimeR
#' Multiplex PCR Primer Design and Analysis.
#'
#' With openPrimeR you can evaluate existing
#' primers or design novel primers for multiplex
#' polymerase chain reaction that are optimized with respect
#' to the coverage of template sequences and the physicochemical
#' properties of the primers.
#'
#' For designing primers, you just need the function
#' \code{\link{design_primers}}
#' from \pkg{openPrimeR}. As a minimal input, this function requires:
#' \describe{
#' \item{A set of template sequences}{You an load a \code{\link{Templates}}
#'   object with \code{\link{read_templates}}.}
#' \item{Settings for primer design}{You can load a \code{\link{DesignSettings}}
#'   object from a (supplied) XML file with \code{\link{read_settings}}.
#' The settings can be easily customized using the setters
#' \code{\link{constraints}}, \code{\link{constraintLimits}},
#' \code{\link{cvg_constraints}}, \code{\link{conOptions}}, and
#' \code{\link{PCR}}.}
#' }
#' For evaluating existing primers you can load a FASTA or CSV file
#' containing the primers and templates of of interest using
#' \code{\link{read_primers}} and \code{\link{read_templates}}, respectively.
#' After evaluating the properties of the primers
#' using \code{\link{check_constraints}}, you can interpret the results
#' with several functions. For example, you can analyze the coverage of
#' the template sequences using \code{\link{get_cvg_stats}}, determine
#' the deviation from the target constraints using
#' \code{\link{plot_constraint_deviation}}, or create a comprehensive report on
#' the analyzed
#' primers using \code{\link{create_report}}.
#' In order to compare several primer sets with each other,
#' you can create a table of the
#' properties of the primer sets using \code{get_comparison_table}
#' or create a full report, again using \code{\link{create_report}}.
#'
#' @section Package options:
#' openPrimeR uses the following options:
#' \describe{
#'   \item{\code{openPrimeR.constraint_order}}{The identifiers of constraints
#' in the order they are applied during the filtering procedure.
#' This order is maintained when loading a \code{DesignSettings} object.}
#'   \item{\code{openPrimeR.relax_order}}{No longer used: the design does not
#'     relax constraints.}
#'   \item{\code{openPrimeR.threads}}{The number of threads of the native
#'     computations, as set by \code{\link{parallel_setup}}. If unset, all
#'     physical cores are used, fewer if memory is short.}
#'   \item{\code{openPrimeR.plot_abbrev}}{The maximal number of allowed
#'     characters for tick labels in plots.}
#'   \item{\code{openPrimeR.plot_colors}}{A named vector providing the names of
#'     ColorBrewer palettes. Each vector entry provides the plotting colors
#'     for a specific type of stratification (i.e. by run, constraint, or
#'     primer).
#'     Palettes available are Accent, Blues, Set1, Set2 and Set3 (ColorBrewer).}
#' }
"_PACKAGE"

# ---- Showcase data sets
#' Showcase Template Sets.
#'
#' Six sets of template sequences with their binding regions assigned, ready
#' for \code{\link{design_primers}} and \code{\link{check_constraints}}. They
#' are the content of the files in the \code{showcase} folder of the package
#' (see \code{\link{example_file}}), which show how to read such files with
#' \code{\link{read_templates}} and \code{\link{assign_binding_regions}}.
#'
#' @rdname Showcase
#' @name Showcase
#' @docType data
#' @keywords datasets
#' @aliases Homo_sapiens_TRBV Mus_musculus_IGHV Coxsackievirus_A10_VP1
#' Enterovirus_A71_VP1 HIV1_subtype_B_pol Lassa_virus OAS_human_IGHV
#' @usage data(Homo_sapiens_TRBV)
#' data(Mus_musculus_IGHV)
#' data(Coxsackievirus_A10_VP1)
#' data(Enterovirus_A71_VP1)
#' data(HIV1_subtype_B_pol)
#' data(Lassa_virus)
#' data(OAS_human_IGHV)
#' @description
#' \describe{
#' \item{\code{Homo_sapiens_TRBV}}{73 coding sequences of the human T cell
#' receptor beta V genes.}
#' \item{\code{Mus_musculus_IGHV}}{115 coding sequences of the mouse
#' immunoglobulin heavy chain V genes.}
#' \item{\code{Coxsackievirus_A10_VP1}}{106 sequences of the VP1 capsid protein
#' of coxsackievirus A10 (894 nt).}
#' \item{\code{Enterovirus_A71_VP1}}{144 sequences of the VP1 capsid protein of
#' enterovirus A71 (888 to 894 nt).}
#' \item{\code{HIV1_subtype_B_pol}}{901 sequences of the pol gene of HIV-1
#' subtype B (2991 to 3039 nt, with the stop codon).}
#' \item{\code{Lassa_virus}}{1,436 near-complete sequences of the two segments of
#' the Lassa virus genome, 768 of the S segment (about 3.4 kb) and 668 of the
#' L segment (about 7.3 kb). The \code{Group} of a template is its segment.}
#' \item{\code{OAS_human_IGHV}}{19,464 sequences of human immunoglobulin heavy
#' chain V segments (258 to 318 nt, framework regions 1 to 3, without leader),
#' from 5' RACE libraries of the Observed Antibody Space. The \code{Group} of a
#' template is its IGHV family.}
#' }
#'
#' @format Each data set is a \code{Templates} object named like the data set.
#' The TRBV and IGHV sets have the leader of every template (the first coding
#' exon) as the binding region of forward primers, which is not expressed: the
#' leader is replaced by the signal peptide of an expression vector in the main
#' use case. The viral sets have no leader, the whole gene is expressed: the
#' binding regions are anchored at the first base for forward primers and at the
#' last base for reverse primers (\code{assign_binding_regions(templates)}).
#' Design both directions of the viral sets with an amplicon limit above the
#' length of the gene (\code{amplicon_max}).
#'
#' \code{Lassa_virus} is a set for detection: every template is a whole segment
#' (one sequence, one template), brought to the orientation of the RefSeq
#' sequences (NC_004296 for S, NC_004297 for L), without identical sequences.
#' The binding regions are not expressed and cover 200 bases per direction and
#' segment: the genes GPC for both directions on S, and L on L, were searched
#' with \code{\link{suggest_binding_regions}} for the intervals that need the
#' fewest primers. A primer set that detects any template has to contain
#' primers for both segments, which have no sequence in common. The genes of
#' the templates (GPC, NP, Z and the polymerase L, found as open reading frames)
#' are in the file \code{Lassa_virus_genes.gff3} of the \code{showcase}
#' folder, to interpret where primers bind; they are not binding regions.
#' Design with \code{off.target = FALSE} if only the detection counts.
#'
#' \code{OAS_human_IGHV} is a large set for the detection of rearrangements of
#' the heavy chain locus by amplification from framework region 1 (FR1). The
#' binding region of forward primers is FR1 of each template, from the first
#' base to the end of FR1 (annotation of the OAS), and is not expressed. A
#' primer may sit anywhere in FR1 but may not extend beyond it, so the region
#' is a limit and not an anchor. The sequences come from libraries made by 5'
#' RACE (template switch), so the 5' ends of the V segments are not biased by
#' V gene primers. The files \code{OAS_human_IGHV_primers.fasta} (49 forward
#' primers that cover every template) and \code{OAS_human_IGHV_design.txt}
#' (how the design was called and what it found) are in the \code{showcase}
#' folder; the design of all templates takes about 30 minutes on 4 cores, so
#' design on a sample of the templates to try it.
#'
#' @source The sequences of TRBV and IGHV are the coding sequences of the
#' human and mouse gene sets of Ensembl (BioMart, biotypes TR_V_gene and
#' IG_V_gene), retrieved on 2026-12-08; only sequences that start with ATG, have
#' unambiguous bases and an annotated first coding exon are included, without
#' duplicate sequences. The viral sequences are the annotated coding sequences
#' of complete genomes in NCBI Nucleotide (GenBank), retrieved on 2026-12-08;
#' the IDs are the GenBank accessions. The \code{OAS_human_IGHV} sequences are
#' the V segments of the unpaired human heavy chain data of the Observed
#' Antibody Space (OAS, \url{https://opig.stats.ox.ac.uk/webapps/oas/}) from 17
#' data units of 16 studies that used 5' RACE or template switching (listed in
#' \code{data-raw/oas_ighv/study_decisions.tsv}), retrieved on 2026-12-12; the
#' IDs name the study. Only productive, in-frame sequences without a stop codon
#' are kept, that start at the first base of FR1 (no leader), end with the
#' cysteine that ends FR3, and have an FR1 of 60 to 90 nt. The Lassa virus sequences are all
#' sequences of the species \emph{Mammarenavirus lassaense} in NCBI Virus
#' (NCBI Nucleotide, file of 2026-12-12) of at least 90 percent of the RefSeq
#' length of their segment. The scripts that made the data sets are in
#' \code{data-raw/showcase_datasets.R} and, for Lassa virus,
#' \code{data-raw/Lassa_virus.R} and \code{data-raw/lassa/}, and for
#' \code{OAS_human_IGHV} \code{data-raw/OAS_human_IGHV.R} and
#' \code{data-raw/oas_ighv/} of the source package.
#' @references Ensembl, \url{https://www.ensembl.org}; please cite Ensembl when
#' you use the TRBV and IGHV sets. NCBI Nucleotide (GenBank),
#' \url{https://www.ncbi.nlm.nih.gov/nucleotide/}. Kovaltsuk A, et al. (2018)
#' Observed Antibody Space: a resource for data mining next-generation
#' sequencing of antibody repertoires. J Immunol 201:2502-2509; Olsen TH,
#' Boyles F, Deane CM (2022) Observed Antibody Space: a diverse database of
#' cleaned, annotated, and translated unpaired and paired antibody sequences.
#' Protein Sci 31:141-146. Please cite OAS and the studies of the sequences
#' when you use \code{OAS_human_IGHV}; the study is part of the ID of a
#' template.
#' @seealso \code{\link{Data}} for the data sets with primers,
#' \code{\link{example_file}} for the files they were made from.
#' @examples
#' data(Homo_sapiens_TRBV)
#' Homo_sapiens_TRBV
#' # the forward primers bind in the leader, which is not expressed
#' head(as.data.frame(Homo_sapiens_TRBV)[, c("ID", "Allowed_Start_fw",
#'     "Allowed_End_fw", "Expressed_fw")])
NULL
