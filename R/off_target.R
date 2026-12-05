# Off-target binding of a final primer set, on the provided templates only.

#' Off-Target Binding of a Primer Set
#'
#' Searches every sequence of a primer set on both strands of the templates.
#' A site is on target if it lies on the strand the sequence is meant for and in
#' the allowed region of its template for that direction. Two sites that face
#' each other, one on each strand, within a maximum distance are a likely
#' product; products of two sites on target are the intended ones and are not
#' listed.
#'
#' If the set has sequences for one direction only, the primer of the other
#' direction is not known. A site off target on the strand the sequences are
#' meant for can then give a product of the wrong length with it.
#'
#' Only the provided templates are examined. Binding anywhere else, for example
#' in genomic DNA or a host transcriptome, is not checked.
#'
#' @param primer.df Primer data frame.
#' @param template.df Template data frame.
#' @param allowed.mismatches Number of mismatches up to which a primer binds.
#' @param allowed.region.definition Whether a site on target has to lie in the
#' allowed region entirely (\code{within}) or in part (\code{any}).
#' @param max.product.length The longest product that is reported.
#' @param max.sites The check fails if there are more sites than this.
#' @param max.products So many products are listed, those with the fewest
#' mismatches and then the shortest; all are counted.
#'
#' @return A list with a data frame \code{sites} (rows of \code{primer.df} and
#' \code{template.df}, the \code{direction} of the sequence, \code{strand},
#' \code{start} and \code{end} on the forward strand, \code{mismatches},
#' \code{on_target}, \code{in_product} and \code{wrong_length}, the last for
#' sites of that kind in a set with one direction), a data frame \code{products}
#' (rows of \code{sites}, \code{template}, \code{length} and
#' \code{mismatches}), the \code{product_count} and the \code{scope} of the
#' check in words.
#' @keywords internal
core_off_targets <- function(primer.df, template.df, allowed.mismatches = 3,
    allowed.region.definition = c("within", "any"), max.product.length = 3000,
    max.sites = 1e6, max.products = 1e4) {
    allowed.region.definition <- match.arg(allowed.region.definition)
    entries <- do.call(rbind, lapply(c("fw", "rev"), function(direction) {
        column <- if (direction == "fw") "Forward" else "Reverse"
        sequences <- as.character(primer.df[[column]])
        used <- which(!is.na(sequences) & sequences != "")
        data.frame(primer = used, sequence = sequences[used],
            direction = rep.int(direction, length(used)),
            stringsAsFactors = FALSE)
    }))
    primers <- stats::setNames(entries$sequence,
        primer.df$ID[entries$primer])
    plus <- stats::setNames(as.character(template.df$Sequence),
        template.df$ID)
    width <- nchar(plus)
    found <- rcpp_off_targets(primers, entries$direction == "rev",
        plus, as.integer(template.df$Allowed_Start_fw) - 1L,
        as.integer(template.df$Allowed_End_fw),
        core_reverse_complement(plus),
        width - as.integer(template.df$Allowed_End_rev),
        width - as.integer(template.df$Allowed_Start_rev) + 1L,
        allowed.region.definition, as.integer(allowed.mismatches),
        as.integer(max.product.length), max.sites, max.products,
        core_threads())
    sites <- found$sites
    sites$direction <- entries$direction[sites$primer]
    sites$primer <- entries$primer[sites$primer]
    columns <- c("primer", "direction", "template", "strand", "start", "end",
        "mismatches", "on_target", "in_product", "wrong_length")
    sites <- sites[, columns]
    products <- found$products
    products$template <- sites$template[products$plus_site]
    list(sites = sites, products = products,
        product_count = found$product_count,
        scope = paste("Only the provided templates were checked.",
            "Off-target binding to other sequences is not examined."))
}
