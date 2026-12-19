# Primer pools (ticket P02-01): parts of a primer set that are mixed in one
# reaction each. Pools are complementary: together they amplify the templates.
# The full set is evaluated once (score_parts) and each pool takes its part of
# the binding events, dimer pairs and off-target sites.
# A pool table has the columns `pool` and `primer` (ID); a primer may be in
# several pools. Partner primers are in every pool.

# the primers that pools were made for, to tell whether they still are these
set_key <- function(primers) {
    sort(paste(as.character(primers$ID), primers$Forward, primers$Reverse),
        method = "radix")
}

# The pools of primers, or NULL: without any, or if primers were removed,
# added or changed since they were evaluated (a subset keeps the attribute).
current_pools <- function(primers) {
    found <- attr(primers, "pools")
    if (is.null(found) || !identical(found$set, set_key(primers))) {
        return(NULL)
    }
    found
}

# whether pools are given as one set of primers per pool
is_pool_list <- function(pools) {
    is.list(pools) && !is.data.frame(pools)
}

# One set of primers and a pool table from a list of primer sets. A primer with
# the same name and sequences in several pools is one primer. Different primers
# under one name are renamed to name_pool, with a message. `primers` are
# further primers: partners, or a set that the pools must be part of.
combine_pools <- function(pools, primers = NULL) {
    named <- length(pools) > 0 && !is.null(names(pools)) &&
        all(nzchar(names(pools))) && !anyDuplicated(names(pools))
    if (!named || !all(vapply(pools, is, logical(1), "Primers"))) {
        stop("'pools' must be a data frame with the columns 'pool' and ",
            "'primer', or a list of 'Primers' objects with a different name ",
            "for each pool.", call. = FALSE)
    }
    if (!is.null(primers)) {
        stop("With a list of primer sets as 'pools', leave 'primer.df' out ",
            "(add partner primers to one of the pools).", call. = FALSE)
    }
    key <- function(x) {
        paste(toupper(as.character(x$Forward)),
            toupper(as.character(x$Reverse)))
    }
    ids <- keys <- character(0)
    table <- list()
    renamed <- character(0)
    combined <- NULL
    run <- as.character(pools[[1]]$Run[1])
    for (pool in names(pools)) {
        set <- pools[[pool]]
        own <- as.character(set$ID)
        sequences <- key(set)
        for (i in seq_along(own)) {
            at <- match(own[i], ids)
            if (!is.na(at) && keys[at] != sequences[i]) {
                new <- paste(own[i], pool, sep = "_")
                if (new %in% ids && keys[match(new, ids)] != sequences[i]) {
                    stop("Pool '", pool, "' has two primers named '", own[i],
                        "'.", call. = FALSE)
                }
                renamed <- c(renamed, new)
                own[i] <- new
            }
            if (!own[i] %in% ids) {
                ids <- c(ids, own[i])
                keys <- c(keys, sequences[i])
            }
        }
        table[[pool]] <- data.frame(pool = pool, primer = own,
            stringsAsFactors = FALSE)
        set$ID <- own
        # one run: the pools are one design, whatever files they come from
        set$Run <- rep(run, nrow(set))
        new <- !own %in% as.character(combined$ID) & !duplicated(own)
        if (any(new)) {
            combined <- if (is.null(combined)) {
                set[new, ]
            } else {
                rbind(combined, set[new, ])
            }
        }
    }
    if (length(renamed) > 0) {
        say("Different primers have the same name in several pools. Renamed: ",
            paste(renamed, collapse = ", "), ".")
    }
    list(primers = combined,
        pools = do.call(rbind, c(table, make.row.names = FALSE)))
}

# The pool table checked against the primers, without repeated rows.
check_pools <- function(pools, primers) {
    if (!is.data.frame(pools) ||
            !all(c("pool", "primer") %in% names(pools)) || nrow(pools) == 0) {
        stop("'pools' must be a data frame with the columns 'pool' and ",
            "'primer'.", call. = FALSE)
    }
    ids <- as.character(primers$ID)
    if (anyDuplicated(ids)) {
        stop("Pools name primers by their ID, but several primers are called ",
            paste(unique(ids[duplicated(ids)]), collapse = ", "),
            ". Give them different IDs.", call. = FALSE)
    }
    table <- data.frame(pool = as.character(pools$pool),
        primer = as.character(pools$primer), stringsAsFactors = FALSE)
    if (anyNA(table) || any(table$pool == "")) {
        stop("'pools' has rows without a pool or a primer.", call. = FALSE)
    }
    unknown <- setdiff(table$primer, ids)
    if (length(unknown) > 0) {
        stop("'pools' names primers that are not in the set: ",
            paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
    partner <- ids[is_partner(primers)]
    empty <- setdiff(table$pool, table$pool[!table$primer %in% partner])
    if (length(empty) > 0) {
        stop("Pools of partner primers only: ",
            paste(empty, collapse = ", "), ".", call. = FALSE)
    }
    unique(table)
}

# The groups that each pool is judged on: those of which it amplifies the most
# templates (ties: all of them). A group that no pool amplifies counts for
# every pool; a pool that leads in no group is judged on the groups that it
# amplifies. A group that is divided between pools counts for each of them
# (shared_pools), unless `share` is FALSE, which gives the groups that name a
# pool. A logical matrix, rows templates and columns pools. Without groups, all
# templates count for every pool.
pool_templates <- function(covered, groups, share = TRUE) {
    own <- matrix(TRUE, nrow(covered), ncol(covered),
        dimnames = dimnames(covered))
    if (length(unique(groups)) < 2) {
        return(own)
    }
    for (group in unique(groups)) {
        at <- which(groups == group)
        count <- colSums(covered[at, , drop = FALSE])
        shared <- if (share) shared_pools(covered[at, , drop = FALSE])
        leads <- if (length(shared) > 0) {
            seq_along(count) %in% shared
        } else {
            count == max(count)
        }
        own[at, ] <- rep(leads, each = length(at))
    }
    # a pool that leads in no group that is amplified is judged on those that
    # it amplifies too
    amplified <- rowSums(covered) > 0
    for (pool in which(colSums(own & amplified) == 0)) {
        own[, pool] <- own[, pool] | groups %in% groups[covered[, pool]]
        if (!any(own[, pool])) {
            own[, pool] <- TRUE
        }
    }
    own
}

# The pools between which a template group is divided: those that it takes to
# amplify all of the group's templates that any pool amplifies, taken one by
# one, the pool that adds most first. `covered`: rows the templates of the
# group, columns the pools. Empty if one pool does it alone.
shared_pools <- function(covered) {
    left <- rowSums(covered) > 0
    chosen <- integer(0)
    while (any(left)) {
        best <- unname(which.max(colSums(covered & left)))
        chosen <- c(chosen, best)
        left <- left & !covered[, best]
    }
    if (length(chosen) > 1) chosen else integer(0)
}

# What each pool is scored on: what it amplifies, and for a group that is
# divided between pools what these amplify together (as for a set without
# groups, where the coverage is that of all pools).
judged_coverage <- function(covered, groups) {
    judged <- covered
    if (length(unique(groups)) < 2) {
        judged[] <- rowSums(covered) > 0
        return(judged)
    }
    for (group in unique(groups)) {
        at <- which(groups == group)
        shared <- shared_pools(covered[at, , drop = FALSE])
        if (length(shared) > 0) {
            together <- rowSums(covered[at, shared, drop = FALSE]) > 0
            judged[at, shared] <- together
        }
    }
    judged
}

# Evaluates each pool of a set, from score_parts() of all its primers.
evaluate_pools <- function(parts, pools) {
    primers <- parts$primers
    templates <- parts$templates
    ids <- as.character(primers$ID)
    partner <- is_partner(primers)
    names.pools <- unique(pools$pool)
    rows <- lapply(names.pools, function(pool) {
        which(ids %in% pools$primer[pools$pool == pool] | partner)
    })
    names(rows) <- names.pools
    results <- lapply(rows, function(x) part_results(parts, x))
    pooled <- which(ids %in% pools$primer | partner)
    together <- part_results(parts, pooled)$binding$covered
    full <- part_results(parts)$binding$covered
    n <- nrow(templates)
    covered <- matrix(unlist(lapply(results, function(x) x$binding$covered)),
        n, length(rows), dimnames = list(NULL, names.pools))
    groups <- as.character(templates$Group)
    groups[is.na(groups)] <- ""
    grouped <- length(unique(groups)) > 1
    own <- pool_templates(covered, groups)
    judged <- judged_coverage(covered, groups)
    # the column of the groups: not every group that a few templates divide
    named <- pool_templates(covered, groups, share = FALSE)
    any.pool <- rowSums(covered) > 0
    cutoff <- parts$options$cross.dimer
    table <- do.call(rbind, lapply(seq_along(rows), function(i) {
        set <- results[[i]]$primers[!is_partner(results[[i]]$primers), ]
        scored <- results[[i]]
        scored$binding$covered <- judged[, i]
        score <- part_score(parts, scored, which(own[, i]))
        energy <- results[[i]]$dimers$energy
        sequences <- c(set$Forward, set$Reverse)
        found <- native_melting_temperatures(sequences[sequences != ""],
            PCR(parts$settings))
        melting <- c(found$lowest, found$highest)
        melting <- melting[!is.na(melting)]
        data.frame(pool = names.pools[i], primers = length(rows[[i]]),
            forward = sum(set$Forward != ""),
            reverse = sum(set$Reverse != ""),
            templates = sum(covered[, i]),
            groups = if (grouped) {
                shown <- groups[named[, i] & covered[, i]]
                paste(unique(shown), collapse = ", ")
            } else {
                ""
            },
            coverage = mean(judged[own[, i], i]),
            worst_dimer = smallest_or_na(energy),
            dimers = sum(energy < cutoff, na.rm = TRUE),
            melting_low = if (length(melting)) min(melting) else NA_real_,
            melting_high = if (length(melting)) max(melting) else NA_real_,
            off_target_sites = results[[i]]$off_target$sites,
            score = score$score, stringsAsFactors = FALSE)
    }))
    if (identical(parts$mode, "both")) {
        widths <- vapply(results, function(x) pool_amplicons(parts, x),
            numeric(2))
        table$amplicon_low <- widths[1, ]
        table$amplicon_high <- widths[2, ]
    }
    if (identical(parts$mode, "both")) {
        one <- table$pool[table$forward == 0 | table$reverse == 0]
        for (pool in one) {
            partners <- primers[rows[[pool]], ]
            partners <- partners[is_partner(partners), ]
            if (nrow(partners) == 0 || table$forward[table$pool == pool] +
                    table$reverse[table$pool == pool] == 0) {
                warning("Pool '", pool, "' has primers of one direction only: ",
                    "it amplifies nothing.", call. = FALSE)
            }
        }
    }
    reason <- rep("", n)
    reason[!any.pool] <- "no primer covers it"
    reason[!any.pool & full] <- "its primers are in no pool"
    reason[!any.pool & together] <- "its primers are in different pools"
    where <- vapply(seq_len(n), function(i) {
        paste(names.pools[covered[i, ]], collapse = ", ")
    }, character(1))
    left <- setdiff(ids[!partner], pools$primer)
    if (length(left) > 0) {
        say("In no pool: ", paste(left, collapse = ", "), ".")
    }
    structure(list(
        pools = table,
        primers = pools,
        templates = data.frame(template = as.character(templates$ID),
            group = groups, covered = any.pool, pools = where,
            n_pools = rowSums(covered), reason = reason,
            stringsAsFactors = FALSE),
        coverage = mean(any.pool),
        score = c(mean = mean(table$score), min = min(table$score),
            max = max(table$score)),
        limit = parts$options$max.per.reaction,
        set = set_key(primers),
        options = pool_options(parts, table, any.pool)
    ), class = "PoolSummary")
}

# the shortest and longest of the amplicons of a pool (NA without any)
pool_amplicons <- function(parts, results) {
    events <- parts$events[parts$events$primer %in% results$primers$ID, ,
        drop = FALSE]
    width <- attr(covering_matrix(events, results$primers, parts$templates,
            parts$options$amplicon, parts$mode), "width")
    width <- width[!is.na(width)]
    if (length(width) == 0) c(NA_real_, NA_real_) else range(width)
}

# The primers (rows) of the best set of at most `limit` primers, partners
# included, or NULL if there is none: of one direction the best subset, of both
# a greedy choice of pairs that is then improved by exchanges.
best_within <- function(parts, limit) {
    partner <- which(is_partner(parts$primers))
    room <- limit - length(partner)
    found <- pool_units(parts)
    if (room < 1 || length(found$weight) == 0) {
        return(NULL)
    }
    if (!identical(parts$mode, "both")) {
        columns <- unlist(found$units)
        covers <- t(found$cover[, rep(seq_along(found$weight), found$weight),
                drop = FALSE])
        if (length(columns) > room) {
            subsets <- best_column_subsets(covers)
            columns <- columns[subsets$index[[which(subsets$size == room)]]]
        }
        return(sort(c(columns, partner)))
    }
    chosen <- integer(0)
    value <- function(primers) sum(found$weight[pool_cover(found, primers)])
    repeat {
        now <- value(chosen)
        add <- lapply(found$units, setdiff, chosen)
        fits <- which(lengths(add) > 0 & lengths(add) <= room - length(chosen))
        gain <- vapply(fits, function(i) {
            (value(c(chosen, add[[i]])) - now) / length(add[[i]])
        }, numeric(1))
        if (length(fits) == 0 || max(gain) <= 0) {
            break
        }
        chosen <- c(chosen, add[[fits[which.max(gain)]]])
    }
    # exchanges of one primer for another, a few rounds
    for (round in seq_len(10)) {
        others <- setdiff(unique(unlist(found$units)), chosen)
        best <- value(chosen)
        swap <- NULL
        for (i in chosen) {
            for (j in others) {
                trial <- c(setdiff(chosen, i), j)
                if (value(trial) > best) {
                    best <- value(trial)
                    swap <- trial
                }
            }
        }
        if (is.null(swap)) {
            break
        }
        chosen <- swap
    }
    if (length(chosen) == 0) NULL else sort(c(chosen, partner))
}

# The choices that a set above the limit leaves: all primers in one tube, the
# pools, or the best smaller set in one tube.
pool_options <- function(parts, table, any.pool) {
    one <- function(name, rows) {
        results <- part_results(parts, rows)
        data.frame(option = name, tubes = 1L,
            primers = as.character(length(rows)),
            coverage = mean(results$binding$covered),
            worst_dimer = smallest_or_na(results$dimers$energy),
            score = format(round(part_score(parts, results)$score, 1)),
            stringsAsFactors = FALSE)
    }
    all <- one("Full set", seq_len(nrow(parts$primers)))
    pools <- data.frame(option = "Pools", tubes = nrow(table),
        primers = paste(table$primers, collapse = ", "),
        coverage = mean(any.pool),
        worst_dimer = smallest_or_na(table$worst_dimer),
        score = sprintf("%.1f (%.1f to %.1f)", mean(table$score),
            min(table$score), max(table$score)),
        stringsAsFactors = FALSE)
    out <- rbind(all, pools)
    limit <- parts$options$max.per.reaction
    if (nrow(parts$primers) > limit) {
        rows <- best_within(parts, limit)
        if (!is.null(rows)) {
            out <- rbind(out, one("Best smaller set", rows))
        }
    }
    out
}

smallest_or_na <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) NA_real_ else min(x)
}

#' The Evaluation of Primer Pools
#'
#' A pool is the primers mixed in one reaction. Pools complement each other: a
#' template is amplified if the primers of one pool amplify it, so a forward
#' primer in one pool and a reverse primer in another amplify nothing together.
#' Dimers and unintended products are those within a pool. Partner primers are
#' in every pool.
#'
#' Each pool has a score as a whole set has one. Its coverage is that of its
#' own template groups (the groups of which it amplifies the most templates, and
#' the groups that no pool amplifies; a pool that has the most of no group is
#' judged on those that it amplifies at all); without groups, it is the
#' coverage of all pools together. A group that is divided between pools counts
#' for each pool that it takes to amplify it, with what these pools amplify
#' together. The column \code{templates} has what each pool amplifies alone.
#'
#' @param x Primers from \code{\link{check_constraints}} with \code{pools}, or
#' the result of \code{\link{design_primers}} for a set of more primers than
#' \code{max_primers_per_reaction} (see \code{\link{ConstraintOptions}}), which
#' divides it into pools.
#' @return A list of class \code{PoolSummary}: \code{pools}, one row per pool
#' (primers, templates, groups, coverage, worst cross dimer and the number of
#' pairs below the cutoff, melting temperatures, off-target sites, score);
#' \code{primers}, the pool table; \code{templates}, one row per template with
#' the \code{pools} that amplify it and why none does; the \code{coverage} of
#' all pools together; the mean, lowest and highest \code{score}; the
#' \code{limit} of primers in a reaction; and \code{options}, the choices: the
#' full set in one tube, the pools and, for a set above the limit, the best
#' smaller set within it.
#' @export
#' @examples
#' data(Ippolito)
#' primers <- Ippolito$primers[1:6, ]
#' pools <- data.frame(pool = rep(c("A", "B"), each = 3), primer = primers$ID)
#' checked <- check_constraints(primers, Ippolito$templates, Ippolito$settings,
#'     pools = pools)
#' pool_summary(checked)
pool_summary <- function(x) {
    found <- if (inherits(x, "DesignResult")) x$pools else current_pools(x)
    if (is.null(found)) {
        stop("No pools were evaluated. Run check_constraints() with 'pools'; ",
            "subsetting or combining primers removes them.", call. = FALSE)
    }
    found
}

#' @export
print.PoolSummary <- function(x, ...) {
    several <- sum(x$templates$n_pools > 1)
    amplified <- format_coverage(sum(x$templates$covered), nrow(x$templates))
    cat(nrow(x$pools), " pools, ", amplified, " templates amplified, ",
        several, " in several pools\n", sep = "")
    cat("Score: mean ", round(x$score[["mean"]], 1), " (",
        round(x$score[["min"]], 1), " to ", round(x$score[["max"]], 1), ")\n",
        sep = "")
    table <- x$pools
    for (column in c("coverage", "worst_dimer", "melting_low",
            "melting_high", "score")) {
        table[[column]] <- round(table[[column]], if (column == "coverage") 3
            else 1)
    }
    print(table, row.names = FALSE)
    reasons <- table(x$templates$reason[!x$templates$covered])
    for (reason in names(reasons)) {
        cat(reasons[[reason]], " templates not amplified: ", reason, "\n",
            sep = "")
    }
    invisible(x)
}
