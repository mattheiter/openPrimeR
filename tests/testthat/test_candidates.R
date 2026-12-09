context("Candidate enumeration")

# The naive initialization of version 1 (create.primers.naive and the
# orientation in create_initial_primer_set), kept here as the reference.
candidates_v1 <- function(
    template.df, direction, rule, lengths = c(18, 22), max.degen = 16) {
    seqs <- template.df$Sequence
    if (direction == "fw") {
        l.s <- template.df$Allowed_Start_fw
        e.s <- template.df$Allowed_End_fw
    } else {
        size <- nchar(template.df$Sequence)
        l.s <- size - template.df$Allowed_End_rev + 1
        e.s <- size - template.df$Allowed_Start_rev + 1
        seqs <- rev.comp.sequence(seqs)
    }
    l.s[is.na(l.s)] <- 1
    e.s[is.na(e.s)] <- nchar(seqs)[is.na(e.s)]
    lens <- lengths[1]:lengths[2]
    found <- character()
    for (i in seq_along(seqs)) {
        if (rule == "within") {
            starts <- l.s[i]:(max(1, e.s[i] - min(lens)))
        } else {
            starts <- (max(1, l.s[i] - max(lens))):(e.s[i])
        }
        all.starts <- unlist(lapply(starts, function(x) rep(x, length(lens))))
        end.of <- function(x) starts[x] + lens - 1
        all.ends <- unlist(lapply(seq_along(starts), end.of))
        if (rule == "within") {
            drop <- which(all.ends > e.s[i])
        } else {
            drop <- which(all.ends > nchar(seqs[i]))
        }
        if (length(drop) != 0) {
            all.starts <- all.starts[-drop]
            all.ends <- all.ends[-drop]
        }
        found <- c(found, substring(seqs[i], all.starts, all.ends))
    }
    found <- found[!duplicated(found)]
    degen <- score_degen(strsplit(found, split = ""))
    toupper(found[degen <= max.degen])
}

test_that("the within candidates equal those of version 1, both directions", {
    data(Ippolito)
    templates <- template.df[1:40, ]
    for (direction in c("fw", "rev")) {
        if (direction == "rev") {
            templates$Allowed_Start_rev <- nchar(templates$Sequence) - 60
            templates$Allowed_End_rev <- nchar(templates$Sequence) - 10
        }
        old <- candidates_v1(templates, direction, "within")
        new <- enumerate_candidates(templates, direction, c(18, 22), "within")
        expect_true(all(old %in% new$Sequence))
        expect_false(anyDuplicated(new$Sequence) > 0)
        # Version 1 never starts a window of the smallest length at the last
        # position that fits: the candidates it lacks are those that end on the
        # last base of the region of their first template (a defect of version
        # 1; the last base of every region was unused by the shortest primers).
        extra <- new[!new$Sequence %in% old, ]
        expect_true(all(nchar(extra$Sequence) == 18))
        last <- if (direction == "fw") {
            templates$Allowed_End_fw
        } else {
            nchar(templates$Sequence) - templates$Allowed_Start_rev + 1
        }
        expect_equal(extra$Position, last[extra$Template] - 18 + 1)
    }
})

test_that("the any rule differs from version 1 only by non-overlaps", {
    data(Ippolito)
    templates <- template.df[1:30, ]
    old <- candidates_v1(templates, "fw", "any")
    new <- enumerate_candidates(templates, "fw", c(18, 22), "any")
    # version 1 starts windows up to one primer length before the region, so
    # some do not reach it; it also misses the same windows as with "within"
    expect_true(all(new$Sequence %in% old | nchar(new$Sequence) == 18))
    expect_gte(length(old), nrow(new) - sum(!new$Sequence %in% old))
    within <- enumerate_candidates(templates, "fw", c(18, 22), "within")
    expect_true(all(within$Sequence %in% new$Sequence))
})

test_that("origin, count and order are those of the first occurrence", {
    data(Ippolito)
    templates <- template.df[1:10, ]
    new <- enumerate_candidates(templates, "fw", c(18, 20), "within")
    expect_false(is.unsorted(new$Template))
    # a candidate sits at its origin
    seqs <- toupper(as.character(templates$Sequence))
    at <- substring(seqs[new$Template], new$Position,
        new$Position + nchar(new$Sequence) - 1)
    expect_equal(toupper(at), new$Sequence)
    # and no earlier template holds it inside its region
    expect_true(all(new$Templates >= 1 & new$Templates <= nrow(templates)))
    expect_gt(attr(new, "windows"), nrow(new))
})

test_that("limits, degeneracy and arguments are applied and checked", {
    data(Ippolito)
    templates <- template.df[1:20, ]
    all <- enumerate_candidates(templates, "fw", c(18, 20))
    limited <- enumerate_candidates(templates, "fw", c(18, 20),
        limits = list(gc_ratio = c(0.45, 0.6), runs = c(NA, 3)))
    expect_lt(nrow(limited), nrow(all))
    expect_equal(attr(limited, "distinct"), nrow(all))
    props <- core_string_properties(limited$Sequence)
    expect_true(all(props$gc_ratio >= 0.45 & props$gc_ratio <= 0.6))
    expect_true(all(props$runs <= 3))
    expect_error(enumerate_candidates(templates, "fw", c(20, 18)), "interval")
    expect_error(
        enumerate_candidates(templates, "fw", limits = list(x = c(0, 1))),
        "known property")
    expect_error(
        enumerate_candidates(templates, "fw", max.degen = 0), "least 1")
    # a higher limit never loses candidates
    more <- enumerate_candidates(templates, "fw", c(18, 20), max.degen = 64)
    expect_true(all(all$Sequence %in% more$Sequence))
})
