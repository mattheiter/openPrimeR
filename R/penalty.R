# The penalty of primers and sets (ticket E7-01, roadmap sections 4.1 and 4.2):
# deviations from the desired ranges in units of a tolerance, binding quality of
# covering events, and the score of a set. All values come from the property
# store, so scoring a primer again computes nothing.

# the properties of the store behind each constraint of the penalty
penalty_properties <- c(gc_clamp = "gc_clamp", gc_ratio = "gc_ratio",
    no_runs = "runs", no_repeats = "repeats",
    melting_temp_range = "melting_temp_range", self_dimerization = "self_dimer",
    secondary_structure = "hairpin")

# the tolerance where the constraint and its limit are equal; provisional until
# E7-11
penalty_fallback_tolerance <- c(gc_clamp = 1, gc_ratio = 0.1, no_runs = 1,
    no_repeats = 1, melting_temp_range = 5, self_dimerization = 2,
    secondary_structure = 2)

#' Ranges and Tolerances of the Primer Penalty
#'
#' The desired range of a property is the range of its constraint. The
#' tolerance on each side is the distance between the constraint and its limit,
#' or a fixed value for the property where the two are equal (or the limit is
#' missing). The length of a primer is a hard limit and has no penalty.
#'
#' @param settings A \code{DesignSettings} object.
#' @param active.constraints Names of the constraints that are scored.
#'
#' @return A data frame with a row for each scored constraint: its name, the
#' range \code{lower} and \code{upper} (\code{NA} for none) and the tolerances
#' \code{tolerance_lower} and \code{tolerance_upper}.
#' @keywords internal
penalty_ranges <- function(settings,
    active.constraints = names(penalty_properties)) {
    wanted <- intersect(active.constraints, names(penalty_properties))
    desired <- constraints(settings)
    limits <- constraintLimits(settings)
    bound <- function(setting, name) {
        if (name %in% names(setting)) as.numeric(setting[[name]]) else NA_real_
    }
    rows <- lapply(wanted, function(name) {
        want <- desired[[name]]
        limit <- limits[[name]]
        fallback <- penalty_fallback_tolerance[[name]]
        side <- function(distance) {
            if (is.na(distance) || distance <= 0) fallback else distance
        }
        lower <- bound(want, "min")
        upper <- bound(want, "max")
        data.frame(constraint = name, lower = lower, upper = upper,
            tolerance_lower = side(lower - bound(limit, "min")),
            tolerance_upper = side(bound(limit, "max") - upper),
            stringsAsFactors = FALSE)
    })
    if (length(rows) == 0) {
        none <- numeric(0)
        empty <- data.frame(constraint = character(0), lower = none,
            upper = none, tolerance_lower = none, tolerance_upper = none,
            stringsAsFactors = FALSE)
        return(empty)
    }
    do.call(rbind, rows)
}

# degeneracy in the last 3 bases (the terminal base counts twice) and N
# positions: one unit of deviation each
degeneracy_deviation <- function(sequences) {
    sequences <- toupper(as.character(sequences))
    sequences[is.na(sequences)] <- ""
    ambiguous <- function(text) {
        lengths(regmatches(text, gregexpr("[^ACGT]", text)))
    }
    # most primers have no ambiguous base, and there are many of them
    odd <- grepl("[^ACGT]", sequences, perl = TRUE)
    out <- integer(length(sequences))
    sequences <- sequences[odd]
    last <- substring(sequences, pmax(nchar(sequences) - 2L, 1L))
    end <- substring(sequences, pmax(nchar(sequences), 1L))
    gaps <- lengths(regmatches(sequences, gregexpr("N", sequences)))
    out[odd] <- ambiguous(last) + ambiguous(end) + gaps
    out
}

#' Deviations of Primers from their Desired Ranges
#'
#' @param sequences Primer sequences, 5' to 3'.
#' @param settings A \code{DesignSettings} object.
#' @param active.constraints Names of the constraints that are scored.
#' @param degeneracy Whether to add the deviation for degeneracy in the last 3
#' bases and for N.
#' @param tails The 5' tail of each primer (recycled), \code{""} for none. Self
#' dimers and hairpins are those of the tail with the primer, and nothing counts
#' that the tail does on its own.
#'
#' @return A numeric matrix, a row per primer and a column per scored
#' property, of the distance outside the range in units of the tolerance, 0
#' inside it. A property with no value for a primer (a missing sequence) counts
#' 0. Degenerate primers are judged on the variant that deviates most, with the
#' melting temperature of each variant at its diluted concentration.
#' @keywords internal
primer_deviations <- function(sequences, settings,
    active.constraints = names(penalty_properties), degeneracy = TRUE,
    tails = "") {
    sequences <- as.character(sequences)
    ranges <- penalty_ranges(settings, active.constraints)
    pcr <- PCR(settings)
    out <- matrix(0, length(sequences), 0)
    columns <- list()
    tails <- rep_len(tails, length(sequences))
    tailed <- any(tails != "")
    oligos <- if (tailed) oligos_of(sequences, tails) else sequences
    outside <- function(low, high, lower, upper, tol.lower, tol.upper) {
        below <- if (anyNA(lower)) 0 else pmax(0, lower - low) / tol.lower
        above <- if (is.na(upper)) 0 else pmax(0, high - upper) / tol.upper
        d <- pmax(below, above)
        d[is.na(d)] <- 0
        d
    }
    for (i in seq_len(nrow(ranges))) {
        r <- ranges[i, ]
        property <- penalty_properties[[r$constraint]]
        if (property == "melting_temp_range") {
            low <- primer_property(sequences, "melting_lowest", pcr)
            high <- primer_property(sequences, "melting_highest", pcr)
        } else if (property %in% c("self_dimer", "hairpin")) {
            low <- high <- primer_property(oligos, property, pcr)
        } else {
            low <- high <- primer_property(sequences, property, pcr)
        }
        lower <- r$lower
        if (tailed && property %in% c("self_dimer", "hairpin") &&
                !is.na(lower)) {
            # not what the tail does alone: no primer changes that
            lower <- pmin(lower, tail_floor(tails, property, pcr),
                na.rm = TRUE)
        }
        columns[[r$constraint]] <- outside(low, high, lower, r$upper,
            r$tolerance_lower, r$tolerance_upper)
    }
    if (degeneracy) {
        columns[["degeneracy"]] <- degeneracy_deviation(sequences)
    }
    if (length(columns) == 0) {
        return(out)
    }
    do.call(cbind, columns)
}

#' The Penalty of a Deviation Matrix
#'
#' \deqn{P = \alpha \max_i d_i + (1 - \alpha) \sum_i d_i}
#'
#' @param deviations A matrix as of \code{primer_deviations}.
#' @param alpha Weight of the largest deviation.
#' @return A numeric vector, 0 for a primer within all ranges.
#' @keywords internal
penalty_from_deviations <- function(deviations, alpha = 0.5) {
    if (!is.numeric(alpha) || length(alpha) != 1 || alpha < 0 || alpha > 1) {
        stop("Please provide a numeric in the interval [0,1] for 'alpha'.")
    }
    if (ncol(deviations) == 0) {
        return(numeric(nrow(deviations)))
    }
    alpha * apply(deviations, 1, max) +
        (1 - alpha) * rowSums(deviations)
}

#' Binding Quality of Covering Events
#'
#' The weight of a covering event in [0, 1]: 0 at the free energy cutoff of the
#' coverage gate, rising linearly to 1 at the saturation level and not above
#' it. An event with a mismatch counts \code{mismatch.factor} of that. The
#' parameters are provisional until E7-11.
#'
#' @param free.energy Free energies of the events in kcal/mol at 37 degrees
#' Celsius.
#' @param mismatches Number of mismatches of each event.
#' @param cutoff The free energy cutoff of the coverage gate.
#' @param saturation The free energy from which the weight is 1.
#' @param mismatch.factor The factor for events with a mismatch.
#' @return The weights; 0 for an unknown free energy.
#' @keywords internal
binding_quality <- function(free.energy, mismatches = 0L, cutoff = -11,
    saturation = cutoff - 4, mismatch.factor = 0.5) {
    mismatches <- rep_len(as.integer(mismatches), length(free.energy))
    rcpp_binding_quality(as.numeric(free.energy), mismatches, cutoff,
        saturation, mismatch.factor)
}

#' Penalty for Off-Target Binding of a Primer
#'
#' An off-target site competes with the binding of the primer on target. The
#' gap is the free energy of the site less the on-target free energy of the
#' primer: the median, over the templates that it binds on target, of its
#' strongest site there. The penalty grows from 0 at a gap of \code{margin}
#' with the smallest gap of the primer, in units of the tolerance, and with the
#' share of templates that have a competing site (a gap below the margin). The
#' margin is a judgement that no lab data calibrates: by the free energies, a
#' site that is 3 kcal/mol weaker is bound about 130 times less at 37 degrees
#' Celsius and equal concentrations.
#'
#' @param gap The smallest gap of each primer in kcal/mol, \code{NA} or
#' \code{Inf} for no site.
#' @param affected Number of templates with a competing site of the primer.
#' @param templates Number of templates.
#' @param margin The gap from which a site does not count.
#' @param tolerance Tolerance in kcal/mol.
#' @return The deviation in units of the tolerance, 0 for a primer without a
#' competing site. It enters the set score and the off-target repair, not the
#' greedy selection.
#' @keywords internal
off_target_penalty <- function(gap, affected, templates, margin = 3,
    tolerance = 2) {
    gap[is.na(gap)] <- Inf
    beyond <- pmax(0, margin - gap) / tolerance
    share <- pmin(1, affected / max(templates, 1))
    beyond * (1 + share)
}

# A summary of the penalties of a set that does not grow with the set size:
# the 90th percentile (not the maximum, which a larger set is more likely to
# exceed) weighted with the mean (P01-09). The worst case stays in the report.
size_free_worst <- function(x, weight = 0.5) {
    weight * unname(stats::quantile(x, 0.9, names = FALSE, type = 8)) +
        (1 - weight) * mean(x)
}

#' Score of a Primer Set
#'
#' \deqn{100 \cdot c \cdot e^{-\lambda Q} \cdot \bar q^{\kappa}}
#' with the coverage \eqn{c}, the set penalty \eqn{Q} and the mean binding
#' quality \eqn{\bar q} of the covered templates. \eqn{Q} weighs the 90th
#' percentile and the mean of the primer penalties, so that it does not grow
#' with the number of primers (a maximum would). The number of primers is not
#' part of the score: it is reported next to the lower bound, for the user to
#' judge. The number is relative to the settings used and not a prediction of
#' lab results. The weights are provisional until E7-11.
#'
#' @param coverage Share of the templates covered, in [0, 1].
#' @param penalties The penalties of the primers of the set.
#' @param quality Mean binding quality of the covered templates, in [0, 1], or
#' \code{NA} to leave the term out.
#' @param extra Further set penalties in units of the tolerance, a named
#' numeric: melting temperature spread, worst cross dimer, off-target.
#' @param alpha Weight of the high end (the 90th percentile) of the primer
#' penalties in \code{Q}; the mean has the rest.
#' @param lambda,kappa Weights of the penalty and quality terms.
#' @return A list with the \code{score}, its \code{components} (value of each
#' factor) and \code{lost}, the points lost to each component, which add up to
#' 100 minus the score.
#' @keywords internal
score_primer_set <- function(coverage, penalties, quality = NA_real_,
    extra = numeric(0), alpha = 0.5, lambda = 0.1, kappa = 0.25) {
    n <- length(penalties)
    q.set <- if (n == 0) 0 else size_free_worst(penalties, alpha)
    q.set <- q.set + sum(extra)
    parts <- c(coverage = -log(max(coverage, 1e-12)), penalty = lambda * q.set,
        quality = if (is.na(quality)) 0 else -kappa * log(max(quality, 1e-12)))
    score <- 100 * exp(-sum(parts))
    total <- sum(parts)
    lost <- if (total > 0) (100 - score) * parts / total else parts
    components <- c(coverage = coverage, penalty = exp(-parts[["penalty"]]),
        quality = exp(-parts[["quality"]]))
    list(score = score, components = components, lost = lost, penalty = q.set)
}
