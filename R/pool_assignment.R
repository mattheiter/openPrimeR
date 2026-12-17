# Dividing a primer set into pools (ticket P02-02).
# What is placed is what amplifies a template, a "unit": one primer in a design
# of one direction, a forward and a reverse primer in one of both. A pool
# amplifies a template if it holds all primers of one of its units. A primer
# may be copied into several pools, and the pools together amplify what the
# whole set does. Goals, in this order: few pools, few copies, no two primers
# with a dimer below the cutoff in a pool, few templates in several pools,
# weaker dimers. All is deterministic (fixed seed) and bounded. The search
# for the pools is in the core (ticket P02-04).

default_max_per_reaction <- 20L

# The units of a set from score_parts() and the templates that each one
# amplifies. Templates with the same units are one pattern (`weight` of them).
# Returns the units (rows of the primers), the logical matrix units x patterns,
# the weights and the pattern of each template (0 if nothing amplifies it).
pool_units <- function(parts) {
    primers <- parts$primers
    ids <- as.character(primers$ID)
    templates <- as.character(parts$templates$ID)
    partner <- is_partner(primers)
    events <- parts$events
    events <- events[events$status == "binds", , drop = FALSE]
    events$row <- match(as.character(events$primer), ids)
    events$at <- match(as.character(events$template), templates)
    events <- events[!is.na(events$at) & !partner[events$row], , drop = FALSE]
    if (identical(parts$mode, "both")) {
        found <- amplifying_pairs(events, primers, parts$options$amplicon)
    } else {
        found <- unique(data.frame(a = events$row, b = events$row,
                at = events$at))
    }
    keys <- paste(found$a, found$b)
    first <- !duplicated(keys)
    order.units <- order(found$a[first], found$b[first])
    a <- found$a[first][order.units]
    b <- found$b[first][order.units]
    units <- lapply(seq_along(a), function(i) unique(c(a[i], b[i])))
    cover <- matrix(FALSE, length(units), length(templates))
    cover[cbind(match(keys, paste(a, b)), found$at)] <- TRUE
    amplified <- colSums(cover) > 0
    signature <- apply(cover, 2, function(x) paste(which(x), collapse = ","))
    patterns <- unique(signature[amplified])
    pattern <- match(signature, patterns, nomatch = 0L)
    pattern[!amplified] <- 0L
    cover <- cover[, match(patterns, signature), drop = FALSE]
    # for pool_cover(): the two primers of each unit, and the cover as numbers
    list(units = units, first = a, second = b, counts = cover + 0,
        cover = cover,
        weight = tabulate(pattern, length(patterns)), pattern = pattern)
}

# The forward and reverse primers (rows `a` and `b`) whose sites on a template
# `at` give an amplicon of an allowed length. A row with both sequences is a
# pair of its own, as in covering_matrix().
amplifying_pairs <- function(events, primers, amplicon) {
    has <- function(column) {
        value <- as.character(primers[[column]])
        !is.na(value) & value != ""
    }
    paired <- has("Forward") & has("Reverse")
    side <- function(direction, column) {
        x <- events[events$direction == direction, c("row", "at", column)]
        names(x) <- c("row", "at", "position")
        x
    }
    pairs <- merge(side("fw", "start"), side("rev", "end"), by = "at",
        suffixes = c(".fw", ".rev"))
    width <- pairs$position.rev - pairs$position.fw + 1
    together <- ifelse(paired[pairs$row.fw] | paired[pairs$row.rev],
        pairs$row.fw == pairs$row.rev, TRUE)
    keep <- together & width >= amplicon[1] & width <= amplicon[2]
    unique(data.frame(a = pairs$row.fw[keep], b = pairs$row.rev[keep],
            at = pairs$at[keep]))
}

# Units that together amplify the patterns `target`: units of primers already
# `chosen` first (they cost nothing), then by the templates gained per added
# primer.
cover_patterns <- function(found, target, chosen = integer(0)) {
    open <- logical(length(found$weight))
    open[target] <- TRUE
    picked <- integer(0)
    while (any(open)) {
        gain <- as.vector(found$cover[, open, drop = FALSE] %*%
                found$weight[open])
        cost <- vapply(found$units, function(u) sum(!u %in% chosen),
            integer(1))
        useful <- which(gain > 0)
        share <- gain[useful] / pmax(cost[useful], 1)
        best <- useful[order(cost[useful] > 0, -share, -gain[useful],
                useful)][1]
        picked <- c(picked, best)
        chosen <- union(chosen, found$units[[best]])
        open <- open & !found$cover[best, ]
    }
    picked
}

# The blocks that are placed into pools, each a set of primers: with groups,
# what each group needs, and the units of a group that needs more primers than
# fit; without groups, the units that the set needs. A list with `blocks` and
# the names of the groups that are `split`.
pool_blocks <- function(found, groups, capacity) {
    single <- function(units) lapply(found$units[units], sort)
    if (length(unique(groups)) < 2) {
        all <- seq_along(found$weight)
        return(list(blocks = unique(single(cover_patterns(found, all))),
                split = character(0)))
    }
    target <- lapply(split(found$pattern, factor(groups, unique(groups))),
        function(x) unique(x[x > 0]))
    target <- target[lengths(target) > 0]
    # the groups that need most go first, so that the others share their primers
    need <- vapply(target, function(x) {
        length(unique(unlist(found$units[cover_patterns(found, x)])))
    }, integer(1))
    blocks <- list()
    split.groups <- character(0)
    chosen <- integer(0)
    for (group in names(target)[order(-need)]) {
        units <- cover_patterns(found, target[[group]], chosen)
        primers <- sort(unique(unlist(found$units[units])))
        chosen <- union(chosen, primers)
        if (length(primers) > capacity) {
            split.groups <- c(split.groups, group)
            blocks <- c(blocks, single(units))
        } else {
            blocks <- c(blocks, list(primers))
        }
    }
    list(blocks = unique(blocks), split = split.groups)
}

# the templates of each pattern that a pool of these primers amplifies
pool_cover <- function(found, primers) {
    # a unit is one primer (first and second alike) or a pair
    inside <- found$first %in% primers & found$second %in% primers
    colSums(found$counts[inside, , drop = FALSE]) > 0
}

pool_primers <- function(blocks, at, k) {
    lapply(seq_len(k), function(i) {
        sort(unique(as.integer(unlist(blocks[at == i]))))
    })
}

# The primers of each pool for the blocks: the fewest pools in which they can
# be packed, of the packings tried the one with the lowest costs (the core,
# core/pools.hpp). `balance` first tries pools that are filled evenly. At the
# timeout the best pools found so far are returned, with a warning.
divide_blocks <- function(blocks, capacity, found, energy, cutoff, balance,
    seed, timeout = Inf) {
    placed <- rcpp_divide_pools(lapply(blocks, as.integer),
        as.integer(found$first), as.integer(found$second), found$cover,
        as.numeric(found$weight), energy, cutoff, as.integer(capacity),
        balance, as.integer(seed), timeout)
    if (placed$interrupted) {
        warning("The division into pools was stopped at the timeout: the ",
            "pools are the best found so far.", call. = FALSE)
    }
    pools <- pool_primers(blocks, placed$at, placed$pools)
    pools[lengths(pools) > 0]
}

# The worst dimer of each two primers (rows), from the dimers of score_parts().
dimer_matrix <- function(parts) {
    n <- nrow(parts$primers)
    energy <- matrix(0, n, n)
    dimers <- parts$dimers[parts$dimers$row_a != parts$dimers$row_b &
            !is.na(parts$dimers$energy), , drop = FALSE]
    # written from the weakest to the strongest: the strongest stays
    dimers <- dimers[order(-dimers$energy), , drop = FALSE]
    energy[cbind(dimers$row_a, dimers$row_b)] <- pmin(dimers$energy, 0)
    pmin(energy, t(energy))
}

# The pool table of a set from score_parts() for at most `max.per.reaction`
# primers in a reaction, or NULL if the set is within it. Partners are in every
# pool and count for the limit. After `timeout` seconds the best pools found so
# far are taken, with a warning.
assign_pools <- function(parts, max.per.reaction, timeout = Inf) {
    primers <- parts$primers
    if (nrow(primers) <= max.per.reaction) {
        return(NULL)
    }
    partner <- is_partner(primers)
    capacity <- max.per.reaction - sum(partner)
    needed <- if (identical(parts$mode, "both")) 2L else 1L
    if (capacity < needed) {
        stop("'max_primers_per_reaction' is ", max.per.reaction, " and there ",
            "are ", sum(partner), " partner primers: no room for the primers ",
            "of the set.", call. = FALSE)
    }
    found <- pool_units(parts)
    if (length(found$weight) == 0) {
        return(NULL)
    }
    groups <- as.character(parts$templates$Group)
    groups[is.na(groups)] <- ""
    placed <- pool_blocks(found, groups, capacity)
    if (length(placed$split) > 0) {
        warning("These groups need more primers than fit into one reaction, ",
            "and are divided between pools: ",
            paste(placed$split, collapse = ", "), ".", call. = FALSE)
    }
    pools <- divide_blocks(placed$blocks, capacity, found,
        dimer_matrix(parts), parts$options$cross.dimer,
        length(unique(groups)) < 2, parts$options$seed, timeout)
    # pools in the order of their first primer
    pools <- pools[order(vapply(pools, min, numeric(1)))]
    ids <- as.character(primers$ID)
    do.call(rbind, lapply(seq_along(pools), function(i) {
        data.frame(pool = as.character(i),
            primer = ids[c(pools[[i]], which(partner))],
            stringsAsFactors = FALSE)
    }))
}

# Divides a set of more than `max.per.reaction` primers into pools and
# evaluates them; NULL for a smaller set.
pools_of_set <- function(primers, templates, settings,
    max.per.reaction = design_options(settings)$max.per.reaction,
    timeout = Inf) {
    if (nrow(primers) <= max.per.reaction) {
        return(NULL)
    }
    parts <- score_parts(primers, templates, settings)
    parts$options$max.per.reaction <- max.per.reaction
    table <- assign_pools(parts, max.per.reaction, timeout)
    if (is.null(table)) {
        return(NULL)
    }
    evaluate_pools(parts, table)
}

# what a design says about its pools
report_pools <- function(pools, grouped) {
    n <- nrow(pools$pools)
    if (n > 4) {
        warning(n, " pools: ", if (grouped) {
            paste0("run the one for your group, or all ", n,
                " if it is unknown.")
        } else {
            paste0("each sample needs ", n, " reactions.")
        }, call. = FALSE)
    }
    invisible(NULL)
}
