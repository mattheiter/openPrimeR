# The off-target penalty of the design (ticket E7-09, roadmap section 3.6).
# Only the provided templates are looked at.
#
# A site binds off target if its free energy passes the cutoff. It can give a
# product if it faces another binding site of the set within the maximal length
# or, in a design of one direction only, lies on the primer's own strand
# outside the allowed region. It counts against its primer if it also competes
# with the primer's binding on target (off_target_penalty). The greedy
# selection does not see this; afterwards a primer with such sites is replaced
# by one that keeps the coverage.

# The binding sites of sequences on both strands. `reverse` says which are
# meant for the reverse strand; `slot` is the number of the sequence.
off_target_sites <- function(sequences, reverse, strands, settings, options,
    external = logical(length(sequences))) {
    if (length(sequences) == 0) {
        # nothing designed, so nothing binds off target
        empty <- data.frame(slot = integer(0), template = character(0),
            plus = logical(0), start = integer(0), end = integer(0),
            on_target = logical(0), own = logical(0), energy = numeric(0),
            external = logical(0))
        return(empty)
    }
    rules <- coverage_rules(settings)
    primers <- data.frame(ID = paste0("s", seq_along(sequences)),
        Forward = ifelse(reverse, "", sequences),
        Reverse = ifelse(reverse, sequences, ""), stringsAsFactors = FALSE)
    found <- core_off_targets(primers, strands, rules$allowed.mismatches,
        rules$region, max.product.length = options$off.target.length,
        max.free.energy = options$off.target, pcr = PCR(settings))
    off_target_table(found$sites, external)
}

# the sites of a report of core_off_targets that bind, as used here
off_target_table <- function(sites, external = logical(0)) {
    sites <- sites[sites$binds, , drop = FALSE]
    plus <- sites$strand == "+"
    # a partner binds outside the templates: every site in them is off target
    partner <- external[sites$primer] %in% TRUE
    data.frame(slot = sites$primer, template = sites$template, plus = plus,
        start = sites$start, end = sites$end,
        on_target = sites$on_target & !partner,
        own = plus == (sites$direction == "fw"), energy = sites$free_energy,
        external = partner)
}

# The on-target free energy of each primer, named by its `by`: the median over
# templates of the strongest site on target
off_target_reference <- function(sites, by = "slot") {
    on <- sites[sites$on_target & !is.na(sites$energy), , drop = FALSE]
    if (nrow(on) == 0) {
        return(stats::setNames(numeric(0), character(0)))
    }
    # in this order the first site of a primer on a template is the strongest
    on <- on[order(on$energy), , drop = FALSE]
    on <- on[!duplicated(on[, c(by, "template")]), , drop = FALSE]
    vapply(split(on$energy, on[[by]]), stats::median, numeric(1))
}

# The gap of each row: its free energy less the on-target one of the primer
# that `key` says, from `reference`. A primer with no site on target below the
# cutoff binds there no better than the cutoff.
off_target_gap <- function(energy, key, reference, cutoff) {
    on <- unname(reference[as.character(key)])
    on[is.na(on)] <- cutoff
    energy - on
}

# The sites off target that can give a product between a site of `first` on the
# plus strand and one of `second` on the minus strand: one row for each such
# site and product, with the primer it makes the product with (`partner`) and
# the free energy of the weaker of the two sites. `by` are the columns the two
# share; further ones of either are kept.
off_target_products <- function(first, second, max.length, by = "template") {
    pairs <- merge(first[first$plus, , drop = FALSE],
        second[!second$plus, , drop = FALSE], by = by,
        suffixes = c(".p", ".m"))
    fits <- pairs$end.p < pairs$start.m &
        pairs$end.m - pairs$start.p + 1 <= max.length &
        !(pairs$on_target.p & pairs$on_target.m)
    pairs <- pairs[fits, , drop = FALSE]
    pairs$energy <- pmax(pairs$energy.p, pairs$energy.m)
    one <- function(side, other) {
        rows <- pairs[!pairs[[paste0("on_target.", side)]], , drop = FALSE]
        rows$slot <- rows[[paste0("slot.", side)]]
        rows$partner <- rows[[paste0("slot.", other)]]
        off_target_columns(rows)
    }
    rbind(one("p", "m"), one("m", "p"))
}

off_target_columns <- function(rows) {
    rows[, intersect(c("slot", "partner", "template", "energy", "candidate"),
            names(rows)), drop = FALSE]
}

# in a design of one direction: sites of the right strand at the wrong place
off_target_misplaced <- function(sites) {
    # a partner has no region of its own where it could be misplaced
    rows <- sites[sites$own & !sites$on_target & !sites$external, ,
        drop = FALSE]
    rows$partner <- rows$slot
    off_target_columns(rows)
}

# all sites of a set that can give a product, with their gap
off_target_rows <- function(sites, single, max.length, cutoff) {
    rows <- off_target_products(sites, sites, max.length)
    if (single) {
        rows <- rbind(rows, off_target_misplaced(sites))
    }
    rows$gap <- off_target_gap(rows$energy, rows$slot,
        off_target_reference(sites), cutoff)
    rows
}

# For each primer that has such sites, named by its slot: the number of
# templates and the strongest free energy of them all, and the number of
# templates with a competing site, the smallest gap and the penalty
off_target_by_primer <- function(rows, templates, margin = 3) {
    if (nrow(rows) == 0) {
        return(data.frame(slot = integer(0), templates = integer(0),
                strongest = numeric(0), competing = integer(0),
                gap = numeric(0), penalty = numeric(0)))
    }
    groups <- split(seq_len(nrow(rows)), rows$slot)
    smallest_of <- function(x) {
        if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
    }
    count <- function(i) length(unique(rows$template[i]))
    affected <- vapply(groups, count, integer(1))
    strongest <- vapply(groups, function(i) {
        smallest_of(rows$energy[i])
    }, numeric(1))
    competing <- vapply(groups, function(i) {
        count(i[which(rows$gap[i] < margin)])
    }, integer(1))
    gap <- vapply(groups, function(i) smallest_of(rows$gap[i]), numeric(1))
    data.frame(slot = as.integer(names(groups)), templates = unname(affected),
        strongest = unname(strongest), competing = unname(competing),
        gap = unname(gap),
        penalty = off_target_penalty(unname(gap), unname(competing),
            templates, margin))
}

# For each of the candidates that could take the place `slot`, the summed
# penalty of the set with it (`totals`). `sites` and `rows` are the sites of
# the set and what counts against its primers; `new` are the sites of the
# candidates with their number in `candidate`. Also returns the rows that stay
# (`fixed`) and those that each candidate would add (`added`).
off_target_trials <- function(sites, rows, slot, new, count, single,
    templates, options) {
    margin <- options$off.target.margin
    rest <- sites[sites$slot != slot, , drop = FALSE]
    fixed <- rows[rows$slot != slot & rows$partner != slot, , drop = FALSE]
    new$slot <- rep.int(slot, nrow(new))
    added <- rbind(
        off_target_products(new, rest, options$off.target.length),
        off_target_products(rest, new, options$off.target.length),
        off_target_products(new, new, options$off.target.length,
            by = c("template", "candidate")))
    if (single) {
        added <- rbind(added, off_target_misplaced(new))
    }
    # the gap to the binding on target of the primer of the row: that of the
    # candidate for its own rows, else that of the primer that stays
    own <- added$slot == slot
    added$gap <- rep(NA_real_, nrow(added))
    added$gap[own] <- off_target_gap(added$energy[own], added$candidate[own],
        off_target_reference(new, "candidate"), options$off.target)
    added$gap[!own] <- off_target_gap(added$energy[!own], added$slot[!own],
        off_target_reference(rest), options$off.target)
    base <- off_target_by_primer(fixed, templates, margin)
    totals <- rep(sum(base$penalty), count)
    competing <- added[which(added$gap < margin), , drop = FALSE]
    if (nrow(competing) == 0) {
        return(list(totals = totals, fixed = fixed, added = added))
    }
    # only the primers a candidate adds rows to change: all candidates at once
    width <- max(competing$slot, base$slot) + 1
    group <- competing$candidate * width + competing$slot
    groups <- unique(group)
    ordered <- order(group, competing$gap)
    gap <- competing$gap[ordered][!duplicated(group[ordered])]
    gap <- gap[match(groups, sort(groups))]
    place <- competing$slot * (templates + 1) + competing$template
    known <- fixed[which(fixed$gap < margin), , drop = FALSE]
    new.template <- !place %in% (known$slot * (templates + 1) +
            known$template)
    new.template <- new.template &
        !duplicated(group * (templates + 1) + competing$template)
    extra <- tabulate(match(group[new.template], groups),
        nbins = length(groups))
    at <- match(groups %% width, base$slot)
    had <- !is.na(at)
    affected <- extra
    affected[had] <- affected[had] + base$competing[at[had]]
    before <- base$gap[at[had]]
    before[is.na(before)] <- Inf
    gap[had] <- pmin(gap[had], before)
    delta <- off_target_penalty(gap, affected, templates, margin)
    delta[had] <- delta[had] - base$penalty[at[had]]
    sums <- rowsum(delta, groups %/% width)
    who <- as.integer(rownames(sums))
    totals[who] <- totals[who] + sums[, 1]
    list(totals = totals, fixed = fixed, added = added)
}

# the sets as one list of slots
off_target_slots <- function(state) {
    directions <- names(state$founds)
    sizes <- vapply(state$founds, function(f) length(f$set), integer(1))
    data.frame(direction = rep(directions, sizes),
        position = sequence(sizes), stringsAsFactors = FALSE)
}

# A replacement for the primer at `slot` that keeps the coverage, forms no more
# bad cross dimers and lowers the off-target penalty of the set by more than it
# adds to the penalty of the primers. NULL if there is none; else the new set
# of the direction and, unless the primer was dropped, the new sites, rows and
# dimer energies.
design_swap_off_target <- function(state, slots, slot, sites, rows, pairs,
    context, window, options, timeout) {
    direction <- slots$direction[slot]
    position <- slots$position[slot]
    prep <- state$preps[[direction]]
    set <- state$founds[[direction]]$set
    coverage <- design_coverage(prep, timeout, options)
    found <- rcpp_design_replacements(coverage, set, position, prep$cost,
        design_in_window(prep, window), options$off.target.candidates,
        core_threads(), timeout)
    if (!found$needed) {
        return(list(set = set[-position]))
    }
    batch <- found$candidates
    if (length(batch) == 0) {
        return(NULL)
    }
    new <- off_target_sites(prep$sequences[prep$allowed[batch]],
        rep(direction == "rev", length(batch)), context$strands,
        context$settings, options)
    new$candidate <- new$slot
    trials <- off_target_trials(sites, rows, slot, new, length(batch),
        context$single, context$templates, options)
    totals <- trials$totals
    now <- sum(off_target_by_primer(rows, context$templates,
            options$off.target.margin)$penalty)
    value <- options$lambda * totals + prep$cost[batch]
    ok <- which(totals < now - 1e-9 &
            value < options$lambda * now + prep$cost[set[position]] - 1e-9)
    if (length(ok) == 0) {
        return(NULL)
    }
    # the dimers are by far the dearest check: only for candidates that would
    # be taken, the best first
    ok <- ok[order(value[ok])]
    size <- 1
    repeat {
        last <- value[ok][min(size, length(ok))]
        group <- ok[value[ok] <= last + 1e-12]
        dimers <- swap_dimers(state, direction, position, pairs,
            batch[group], context$pcr, options)
        passed <- which(dimers$now <= dimers$before &
                dimers$far <= dimers$before.outer)
        if (length(passed) > 0) {
            break
        }
        ok <- ok[-seq_along(group)]
        size <- 2 * size
        if (length(ok) == 0) {
            return(NULL)
        }
    }
    passed <- passed[value[group[passed]] <=
            min(value[group[passed]]) + 1e-12]
    if (length(passed) > 1) {
        passed <- passed[order(group[passed])]
        quality <- rcpp_design_replacement_quality(coverage, set, position,
            batch[group[passed]], core_threads(), timeout)
        passed <- passed[which.max(quality)]
    }
    ok <- group[passed]
    set[position] <- batch[ok]
    mine <- new[new$candidate == ok, names(sites), drop = FALSE]
    mine$slot <- rep.int(slot, nrow(mine))
    added <- trials$added[trials$added$candidate == ok, , drop = FALSE]
    list(set = set,
        sites = rbind(sites[sites$slot != slot, , drop = FALSE], mine),
        rows = rbind(trials$fixed, added[, names(rows), drop = FALSE]),
        pairs = dimers$pairs, energy = dimers$energy[, passed])
}

# Replaces primers with off-target sites that count, the worst first. Every
# swap lowers the penalty of the set, every primer is tried once and there are
# at most twice as many tries as primers. It runs only if the design evaluates
# the off-target binding (option check.off.target).
design_repair_off_target <- function(state, template.df, settings, window,
    options, left) {
    started <- proc.time()[["elapsed"]]
    context <- list(strands = core_prepare_templates(template.df),
        settings = settings, pcr = PCR(settings),
        templates = nrow(template.df), single = length(state$founds) == 1)
    search <- function(slots) {
        sequences <- unlist(lapply(names(state$founds), function(d) {
            design_sequences(state, d)
        }))
        partners <- state$partners
        external <- rep(c(FALSE, TRUE),
            c(length(sequences), length(partners$sequences)))
        off_target_sites(c(sequences, partners$sequences),
            c(slots$direction == "rev", partners$reverse),
            context$strands, settings, options, external)
    }
    rows_of <- function(sites) {
        off_target_rows(sites, context$single, options$off.target.length,
            options$off.target)
    }
    measure <- function(rows) {
        off_target_by_primer(rows, context$templates,
            options$off.target.margin)
    }
    # the primers that can be replaced; the slots after them are the partners
    own <- function(flagged) {
        flagged$penalty > 0 & flagged$slot <= nrow(slots)
    }
    slots <- off_target_slots(state)
    sites <- search(slots)
    rows <- rows_of(sites)
    flagged <- measure(rows)
    first <- flagged[own(flagged), , drop = FALSE]
    pairs <- state$pairs
    state$pairs <- NULL
    tried <- character(0)
    changed <- character(0)
    swaps <- 0L
    limit <- 2 * nrow(slots)
    while (length(tried) < limit) {
        worst <- flagged[own(flagged), , drop = FALSE]
        worst <- worst$slot[order(-worst$penalty, worst$slot)]
        ids <- vapply(worst, function(k) {
            d <- slots$direction[k]
            paste(d, state$founds[[d]]$set[slots$position[k]])
        }, character(1))
        open <- which(!ids %in% tried)
        if (length(open) == 0) {
            break
        }
        slot <- worst[open[1]]
        tried <- c(tried, ids[open[1]])
        swap <- design_swap_off_target(state, slots, slot, sites, rows, pairs,
            context, window, options, left("off-target binding"))
        if (is.null(swap)) {
            next
        }
        direction <- slots$direction[slot]
        state$founds[[direction]]$set <- swap$set
        if (is.null(swap$sites)) {
            # a primer was dropped: the numbers of the others move
            pairs <- drop_dimer_pairs(pairs, direction, slots$position[slot])
            slots <- off_target_slots(state)
            sites <- sites[sites$slot != slot, , drop = FALSE]
            later <- sites$slot > slot
            sites$slot[later] <- sites$slot[later] - 1L
            rows <- rows_of(sites)
        } else {
            sites <- swap$sites
            rows <- swap$rows
            pairs$energy[swap$pairs] <- swap$energy
        }
        flagged <- measure(rows)
        changed <- union(changed, direction)
        swaps <- swaps + 1L
    }
    state <- design_reassess(state, changed, window, options, left)
    last <- flagged[own(flagged), , drop = FALSE]
    state$off.target <- list(before = sum(first$penalty),
        after = sum(last$penalty),
        flagged.before = nrow(first),
        flagged.after = nrow(last), swaps = swaps,
        tried = length(tried), seconds = proc.time()[["elapsed"]] - started)
    # the pairs of the dimer repair are those of the sets as they are now
    if (swaps > 0 && !is.null(state$dimers)) {
        bad <- pairs[repairable_pairs(pairs, options$cross.dimer), ,
            drop = FALSE]
        reason <- state$dimers$remaining$reason
        state$dimers$after <- nrow(bad)
        state$dimers$remaining <- if (nrow(bad) > 0) {
            cbind(bad, reason = if (length(reason) > 0) reason[1] else
                    "no replacement keeps the coverage")
        } else {
            bad
        }
    }
    state
}
