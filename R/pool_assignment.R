# Dividing a primer set into pools (ticket P02-02).
# What is placed is what amplifies a template, a "unit": one primer in a design
# of one direction, a forward and a reverse primer in one of both. A pool
# amplifies a template if it holds all primers of one of its units. A primer
# may be copied into several pools, and the pools together amplify what the
# whole set does. Goals, in this order: few pools, few copies, no two primers
# with a dimer below the cutoff in a pool, few templates in several pools,
# weaker dimers. All is deterministic (fixed seed) and bounded.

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

# the dimers below the cutoff within a pool, and its worst dimer (as a positive
# number); `energy` is symmetric and 0 on the diagonal
pool_dimers <- function(primers, energy, cutoff) {
    pairs <- energy[primers, primers, drop = FALSE]
    c(sum(pairs < cutoff) / 2, -min(0, pairs))
}

# What is to be made small, in this order: pools, primers over all pools,
# dimers below the cutoff within a pool, templates in several pools, and the
# worst dimer of each pool (summed). `energy` is the matrix of the worst dimer
# of each two primers.
pool_cost <- function(pools, found, energy, cutoff) {
    pools <- pools[lengths(pools) > 0]
    strong <- worst <- 0
    count <- integer(length(found$weight))
    for (primers in pools) {
        dimers <- pool_dimers(primers, energy, cutoff)
        strong <- strong + dimers[1]
        worst <- worst + dimers[2]
        count <- count + pool_cover(found, primers)
    }
    c(length(pools), sum(lengths(pools)), strong,
        sum(found$weight[count > 1]), worst)
}

# whether the costs `a` are lower than `b`, the first entry counting most
cost_less <- function(a, b) {
    differs <- which(abs(a - b) > 1e-9)
    length(differs) > 0 && a[differs[1]] < b[differs[1]]
}

pool_primers <- function(blocks, at, k) {
    lapply(seq_len(k), function(i) {
        sort(unique(as.integer(unlist(blocks[at == i]))))
    })
}

# Places the blocks in the given order into `k` pools of at most `capacity`
# primers: where it adds the fewest primers, then the fewest strong dimers,
# then into the smallest pool. NULL if a block fits nowhere.
pack_blocks <- function(blocks, order.blocks, k, capacity, energy, cutoff) {
    pools <- rep(list(integer(0)), k)
    at <- integer(length(blocks))
    for (i in order.blocks) {
        new <- lapply(pools, function(p) setdiff(blocks[[i]], p))
        size <- lengths(pools)
        fits <- which(size + lengths(new) <= capacity)
        if (length(fits) == 0) {
            return(NULL)
        }
        strong <- vapply(fits, function(j) {
            sum(energy[new[[j]], pools[[j]]] < cutoff)
        }, numeric(1))
        best <- fits[order(lengths(new)[fits], strong, size[fits])][1]
        pools[[best]] <- c(pools[[best]], new[[best]])
        at[i] <- best
    }
    at
}

# Moves single blocks and swaps two of them while that lowers the costs, for at
# most `passes` rounds. A candidate changes two pools: only these are scored
# again, and only as far as it takes to tell that the candidate is not better
# (ticket P01-16: a design of 195 primers has some 20,000 candidates a round).
improve_pools <- function(blocks, at, k, capacity, found, energy, cutoff,
    passes = 20L) {
    members <- function(at, i) {
        as.integer(unique(unlist(blocks[at == i], use.names = FALSE)))
    }
    # the pools of `at` and what they add to the costs
    now <- new.env(parent = emptyenv())
    now$pools <- lapply(seq_len(k), function(i) members(at, i))
    now$size <- lengths(now$pools)
    now$dimers <- vapply(now$pools, pool_dimers, numeric(2), energy, cutoff)
    now$covers <- lapply(now$pools, function(p) pool_cover(found, p))
    now$count <- Reduce(`+`, now$covers, integer(length(found$weight)))
    now$best <- pool_cost(now$pools, found, energy, cutoff)
    # takes the candidate if its costs are lower; `changed` are the two pools
    # in which it differs
    take <- function(candidate, changed) {
        new <- lapply(changed, function(i) members(candidate, i))
        new.size <- now$size
        new.size[changed] <- lengths(new)
        if (any(new.size > capacity)) {
            return(FALSE)
        }
        cost <- c(sum(new.size > 0), sum(new.size))
        if (cost_less(now$best[1:2], cost)) {
            return(FALSE)
        }
        new.dimers <- now$dimers
        for (i in 1:2) {
            new.dimers[, changed[i]] <- pool_dimers(new[[i]], energy, cutoff)
        }
        cost <- c(cost, sum(new.dimers[1, ]))
        if (cost_less(now$best[1:3], cost)) {
            return(FALSE)
        }
        new.covers <- lapply(new, function(p) pool_cover(found, p))
        new.count <- now$count - now$covers[[changed[1]]] -
            now$covers[[changed[2]]] +
            new.covers[[1]] + new.covers[[2]]
        cost <- c(cost, sum(found$weight[new.count > 1]), sum(new.dimers[2, ]))
        if (!cost_less(cost, now$best)) {
            return(FALSE)
        }
        now$pools[changed] <- new
        now$size <- new.size
        now$dimers <- new.dimers
        now$covers[changed] <- new.covers
        now$count <- new.count
        now$best <- cost
        TRUE
    }
    n <- length(blocks)
    for (pass in seq_len(passes)) {
        changed <- FALSE
        for (i in seq_len(n)) {
            for (j in seq_len(k)) {
                if (at[i] != j) {
                    candidate <- at
                    candidate[i] <- j
                    if (take(candidate, c(at[i], j))) {
                        at <- candidate
                        changed <- TRUE
                    }
                }
            }
        }
        for (i in seq_len(n - 1)) {
            for (j in (i + 1):n) {
                if (at[i] != at[j]) {
                    candidate <- at
                    candidate[c(i, j)] <- candidate[c(j, i)]
                    if (take(candidate, at[c(i, j)])) {
                        at <- candidate
                        changed <- TRUE
                    }
                }
            }
        }
        if (!changed) {
            break
        }
    }
    list(at = at, cost = now$best)
}

# runs `code` with the random numbers of `seed`, and leaves those of the
# session as they were
with_pool_seed <- function(seed, code) {
    session <- globalenv()
    name <- ".Random.seed"
    had <- exists(name, session, inherits = FALSE)
    old <- if (had) get(name, session)
    on.exit(if (had) {
        assign(name, old, session)
    } else {
        rm(list = name, envir = session)
    })
    set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
    code
}

# The primers of each pool for the blocks: the fewest pools in which they can
# be packed, of the packings tried the one with the lowest costs. `balance`
# first tries pools that are filled evenly.
divide_blocks <- function(blocks, capacity, found, energy, cutoff, balance,
    seed, starts = 20L) {
    size <- lengths(blocks)
    n.primers <- length(unique(unlist(blocks)))
    orders <- with_pool_seed(seed, c(list(order(-size)),
            lapply(seq_len(starts), function(i) sample(length(blocks)))))
    for (k in seq(ceiling(n.primers / capacity), length(blocks))) {
        limits <- if (balance) {
            seq(ceiling(n.primers / k), capacity)
        } else {
            capacity
        }
        for (limit in limits) {
            packed <- lapply(orders, function(o) {
                pack_blocks(blocks, o, k, limit, energy, cutoff)
            })
            packed <- unique(packed[!vapply(packed, is.null, logical(1))])
            if (length(packed) == 0) {
                next
            }
            costs <- lapply(packed, function(at) {
                pool_cost(pool_primers(blocks, at, k), found, energy, cutoff)
            })
            # the few best starts are improved
            ranked <- do.call(order, as.data.frame(do.call(rbind, costs)))
            best <- NULL
            for (at in packed[utils::head(ranked, 3)]) {
                better <- improve_pools(blocks, at, k, limit, found, energy,
                    cutoff)
                if (is.null(best) || cost_less(better$cost, best$cost)) {
                    best <- better
                }
            }
            pools <- pool_primers(blocks, best$at, k)
            return(pools[lengths(pools) > 0])
        }
    }
    stop("The primers cannot be divided into pools.", call. = FALSE)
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
# pool and count for the limit.
assign_pools <- function(parts, max.per.reaction) {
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
        length(unique(groups)) < 2, parts$options$seed)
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
    max.per.reaction = design_options(settings)$max.per.reaction) {
    if (nrow(primers) <= max.per.reaction) {
        return(NULL)
    }
    parts <- score_parts(primers, templates, settings)
    parts$options$max.per.reaction <- max.per.reaction
    table <- assign_pools(parts, max.per.reaction)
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
