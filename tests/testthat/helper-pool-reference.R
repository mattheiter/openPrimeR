# The division into pools as R code before ticket P02-04, kept as the
# reference for the C++ core: the same rule (few pools, few primers, strong
# dimers apart, few templates in several pools, weak dimers), a different
# random generator for the starting orders. `pool_cover` and `pool_primers` are
# those of the package.

# the dimers below the cutoff within a pool, and its worst dimer (as a positive
# number); `energy` is symmetric and 0 on the diagonal
ref_pool_dimers <- function(primers, energy, cutoff) {
    pairs <- energy[primers, primers, drop = FALSE]
    c(sum(pairs < cutoff) / 2, -min(0, pairs))
}

# What is to be made small, in this order: pools, primers over all pools,
# dimers below the cutoff within a pool, templates in several pools, and the
# worst dimer of each pool (summed). `energy` is the matrix of the worst dimer
# of each two primers.
ref_pool_cost <- function(pools, found, energy, cutoff) {
    pools <- pools[lengths(pools) > 0]
    strong <- worst <- 0
    count <- integer(length(found$weight))
    for (primers in pools) {
        dimers <- ref_pool_dimers(primers, energy, cutoff)
        strong <- strong + dimers[1]
        worst <- worst + dimers[2]
        count <- count + pool_cover(found, primers)
    }
    c(length(pools), sum(lengths(pools)), strong,
        sum(found$weight[count > 1]), worst)
}


# whether the costs `a` are lower than `b`, the first entry counting most
ref_cost_less <- function(a, b) {
    differs <- which(abs(a - b) > 1e-9)
    length(differs) > 0 && a[differs[1]] < b[differs[1]]
}


# Places the blocks in the given order into `k` pools of at most `capacity`
# primers: where it adds the fewest primers, then the fewest strong dimers,
# then into the smallest pool. NULL if a block fits nowhere.
ref_pack_blocks <- function(blocks, order.blocks, k, capacity, energy,
    cutoff) {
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
ref_improve_pools <- function(blocks, at, k, capacity, found, energy, cutoff,
    passes = 20L) {
    members <- function(at, i) {
        as.integer(unique(unlist(blocks[at == i], use.names = FALSE)))
    }
    # the pools of `at` and what they add to the costs
    now <- new.env(parent = emptyenv())
    now$pools <- lapply(seq_len(k), function(i) members(at, i))
    now$size <- lengths(now$pools)
    now$dimers <- vapply(now$pools, ref_pool_dimers, numeric(2), energy,
        cutoff)
    now$covers <- lapply(now$pools, function(p) pool_cover(found, p))
    now$count <- Reduce(`+`, now$covers, integer(length(found$weight)))
    now$best <- ref_pool_cost(now$pools, found, energy, cutoff)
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
        if (ref_cost_less(now$best[1:2], cost)) {
            return(FALSE)
        }
        new.dimers <- now$dimers
        for (i in 1:2) {
            new.dimers[, changed[i]] <- ref_pool_dimers(new[[i]], energy,
                cutoff)
        }
        cost <- c(cost, sum(new.dimers[1, ]))
        if (ref_cost_less(now$best[1:3], cost)) {
            return(FALSE)
        }
        new.covers <- lapply(new, function(p) pool_cover(found, p))
        new.count <- now$count - now$covers[[changed[1]]] -
            now$covers[[changed[2]]] +
            new.covers[[1]] + new.covers[[2]]
        cost <- c(cost, sum(found$weight[new.count > 1]), sum(new.dimers[2, ]))
        if (!ref_cost_less(cost, now$best)) {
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
ref_with_pool_seed <- function(seed, code) {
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
ref_divide_blocks <- function(blocks, capacity, found, energy, cutoff, balance,
    seed, starts = 20L) {
    size <- lengths(blocks)
    n.primers <- length(unique(unlist(blocks)))
    orders <- ref_with_pool_seed(seed, c(list(order(-size)),
            lapply(seq_len(starts), function(i) sample(length(blocks)))))
    for (k in seq(ceiling(n.primers / capacity), length(blocks))) {
        limits <- if (balance) {
            seq(ceiling(n.primers / k), capacity)
        } else {
            capacity
        }
        for (limit in limits) {
            packed <- lapply(orders, function(o) {
                ref_pack_blocks(blocks, o, k, limit, energy, cutoff)
            })
            packed <- unique(packed[!vapply(packed, is.null, logical(1))])
            if (length(packed) == 0) {
                next
            }
            costs <- lapply(packed, function(at) {
                ref_pool_cost(pool_primers(blocks, at, k), found, energy,
                    cutoff)
            })
            # the few best starts are improved
            ranked <- do.call(order, as.data.frame(do.call(rbind, costs)))
            best <- NULL
            for (at in packed[utils::head(ranked, 3)]) {
                better <- ref_improve_pools(blocks, at, k, limit, found, energy,
                    cutoff)
                first <- is.null(best)
                if (first || ref_cost_less(better$cost, best$cost)) {
                    best <- better
                }
            }
            pools <- pool_primers(blocks, best$at, k)
            return(pools[lengths(pools) > 0])
        }
    }
    stop("The primers cannot be divided into pools.", call. = FALSE)
}
