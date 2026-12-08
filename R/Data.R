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
#'  
#' @format The data sets hold inputs only: primers, templates and settings,
#' without results. Evaluate them with \code{check_constraints} to get the
#' coverage and the properties of the primers. The results that version 1 stored
#' with them are gone.
#'
#' For the \code{RefCoverage} data set, \code{ref.data} holds the experimental
#' result of 940 pairs of 20 individual forward primers (from Tiller et al. and
#' designed by openPrimeR) and 47 IGHV templates: the column
#' \code{Experimental_Coverage} says whether the template was amplified.
#' \code{primer.data} holds the primers and templates of the two sets. The
#' properties that version 1 computed for the experiment (\code{feature.matrix})
#' are not stored any more.
#'
#' The allowed region of the forward primers in the templates of the
#' \code{Ippolito}, \code{Tiller} and \code{Comparison} data sets is the leader
#' and the first framework region (25 codons in the IMGT numbering), since the
#' published primers bind there. Use \code{assign_binding_regions} to change it,
#' for example to the leader alone.
#'
#' For the \code{Ippolito} data set, 
#' \code{primer.df} provides a \code{Primers} object containing
#' the set of primers from Ippolito et al.
#' \code{template.df} provides
#' a \code{Templates} object containing functional, human IGHV
#' templates for, and \code{settings} provides a 
#' \code{DesignSettings} object providing the used analysis settings.
#'
#' For the \code{Comparison} data set, \code{primer.data} and \code{template.data} are
#' lists of \code{Primers} and \code{Templates} objects, respectively.
#' 
#' For the \code{Tiller} data set, \code{tiller.primer.df} 
#' provides a \code{Primers} object, \code{tiller.template.df} provides 
#' the corresponding \code{Templates} object, and \code{tiller.settings} 
#' provides the \code{DesignSettings} object that was used
#' for evaluating \code{tiller.primer.df}.
NULL
