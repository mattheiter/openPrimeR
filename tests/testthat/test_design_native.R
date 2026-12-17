context("Design on the core")

small_design <- function(n = 40, direction = "fw", ...) {
    use_ippolito()
    template.df <- leader_templates(template.df)
    suppressMessages(suppressWarnings(
        design_primers(template.df[seq_len(n), ], direction, settings, ...)))
}

test_that("a design covers what it reports and says what it could reach", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    result <- small_design(40)
    report <- result$report$fw
    expect_equal(report$stop, "complete")
    expect_lte(report$size, report$greedy_size)
    expect_lte(report$lower_bound, report$size)
    expect_equal(report$coverable, 40 - report$unreachable)
    expect_equal(report$subsets$covered[nrow(report$subsets)],
        report$coverable)
    expect_true(all(diff(report$subsets$covered) >= 0))
    covered <- as.numeric(get_cvg_ratio(result$opti, template.df[1:40, ]))
    expect_equal(covered * 40, report$coverable)
})

test_that("a design is repeatable and no rejected primer is selected", {
    one <- small_design(30)
    two <- small_design(30)
    expect_equal(one$opti$Forward, two$opti$Forward)
    use_ippolito()
    template.df <- leader_templates(template.df)
    limits <- design_hard_limits(settings)
    store <- property_store(as.character(one$opti$Forward))
    failed <- store_tiered(store, limits, PCR(settings))$failed
    expect_true(all(is.na(failed)))
})

test_that("both directions are designed with the same code", {
    result <- small_design(20, "both")
    expect_true(all(c("fw", "rev") %in% names(result$report)))
    expect_true(any(result$opti$Forward != ""))
    expect_true(any(result$opti$Reverse != ""))
})

test_that("a lower required coverage gives a set no larger", {
    full <- small_design(40)
    half <- small_design(40, required.cvg = 0.5)
    expect_lte(nrow(half$opti), nrow(full$opti))
    expect_equal(half$report$fw$stop, "target")
})

test_that("an impossible design ends with a report, not a loop", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    constraints(settings)$gc_ratio <- c(min = 0.99, max = 1)
    constraintLimits(settings)$gc_ratio <- c(min = 0.99, max = 1)
    run <- function() {
        suppressMessages(design_primers(template.df[1:10, ], "fw", settings))
    }
    expect_warning(result <- run(), "rejected by: .*gc_ratio")
    expect_null(result)
})

test_that("diagnostic files are no longer written", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    where <- tempfile()
    expect_warning(suppressMessages(
        design_primers(template.df[1:5, ], "fw", settings,
            cur.results.loc = where)), "has no effect")
    expect_false(file.exists(where))
})

test_that("melting windows have the width of the allowed spread", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    sub <- template.df[1:30, ]
    lengths <- filters(settings)$primer_length
    region <- conOptions(settings)$allowed_region_definition
    initial <- function() {
        get_initial_primers("t", sub, lengths, "fw", region, max.degen = 1,
            cluster.mismatches = 2)
    }
    candidates <- suppressMessages(initial())
    prep <- design_prepare(sub, "fw", candidates, settings)
    windows <- design_windows(list(prep), settings)
    spread <- unname(opti(settings)$melting_temp_diff["max"])
    if (!is.null(windows)) {
        expect_equal(windows$to - windows$from, rep(spread, nrow(windows)))
    }
    expect_true(is.null(windows) || nrow(windows) >= 1)
})

test_that("a pair design reports amplicons and keeps pair coverage", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    result <- suppressMessages(suppressWarnings(
        design_primers(template.df[1:30, ], "both", settings)))
    pairs <- result$report$pairs
    expect_equal(nrow(pairs), 30)
    expect_true(all(c("forward", "reverse", "amplicon_ok") %in% names(pairs)))
    expect_true(all(c("fw", "rev") %in% names(result$report)))
    # the reverse set was designed for what the forward set covers
    expect_true(all(pairs$forward[pairs$reverse]))
})

test_that("the amplicon check uses the allowed lengths", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    result <- suppressMessages(suppressWarnings(
        design_primers(template.df[1:20, ], "both", settings)))
    wide <- amplicon_report(result$opti, template.df[1:20, ], settings,
        c(1, 1e6))
    narrow <- amplicon_report(result$opti, template.df[1:20, ], settings,
        c(1, 2))
    both <- wide$forward & wide$reverse
    expect_equal(wide$amplicon_ok[both], rep(TRUE, sum(both)))
    expect_false(any(narrow$amplicon_ok))
})

test_that("the evaluation of a both-direction design agrees with it", {
    use_ippolito()
    template.df <- leader_templates(template.df)[1:20, ]
    result <- suppressMessages(suppressWarnings(
        design_primers(template.df, "both", settings)))
    # the result holds single primers of both directions (no pairs)
    expect_false(any(result$opti$Forward != "" & result$opti$Reverse != ""))
    pairs <- result$report$pairs
    amplifying <- pairs$forward & pairs$reverse & pairs$amplicon_ok
    evaluated <- suppressWarnings(suppressMessages(
        evaluate_set(result$opti, template.df, settings)))
    expect_equal(evaluated$templates$covered, unname(amplifying))
    expect_equal(evaluation(result$opti)$set$coverage, mean(amplifying))
    # with no amplicon allowed, no template is covered and the reason says so
    short <- settings
    conOptions(short)$amplicon_min <- 1
    conOptions(short)$amplicon_max <- 2
    none <- suppressWarnings(suppressMessages(
        evaluate_set(result$opti, template.df, short)))
    expect_equal(sum(none$templates$covered), 0)
    reasons <- none$templates$reason[pairs$forward & pairs$reverse]
    expect_true(all(reasons == "no amplicon of the allowed length"))
    expect_true(all(is.na(none$templates$amplicon_length)))
    # a covered template has its shortest amplicon within the limits
    lengths <- evaluated$templates$amplicon_length[evaluated$templates$covered]
    expect_true(all(lengths >= 70 & lengths <= 1000))
})

test_that("late repair removes bad cross dimers where a swap keeps coverage", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    result <- suppressMessages(suppressWarnings(
        design_primers(template.df[1:40, ], "both", settings)))
    dimers <- result$report$dimers
    shown <- c("before", "after", "swaps", "attempts", "remaining", "seconds")
    expect_true(all(shown %in% names(dimers)))
    expect_lte(dimers$after, dimers$before)
    expect_equal(dimers$swaps, sum(dimers$attempts$accepted))
    # what is left is reported with a reason
    expect_equal(nrow(dimers$remaining), dimers$after)
    # a swap never lowers the coverage of a set
    expect_equal(result$report$fw$stop, "complete")
})

test_that("the repair can be switched off and the pairs are still reported", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    run <- function(repair) {
        options <- design_options(settings)
        options$cross.dimer <- -4
        options$cross.dimer.outer <- -6
        options$repair.dimers <- repair
        design <- function() {
            design_primers_native(template.df[1:40, ], "fw", settings, 1, Inf,
                1, NULL, "t", 0, options = options)
        }
        suppressMessages(suppressWarnings(design()))
    }
    off <- run(FALSE)$report$dimers
    expect_gt(off$before, 0)
    expect_equal(off$swaps, 0)
    expect_equal(off$after, off$before)
    expect_equal(unique(off$remaining$reason), "repair switched off")
    expect_lt(run(TRUE)$report$dimers$after, off$after)
    invalid <- function() {
        design_primers(template.df[1:2, ], "fw", settings, repair.dimers = NA)
    }
    expect_error(suppressMessages(invalid()), "TRUE or FALSE")
})

test_that("a stricter cutoff repairs more pairs without losing coverage", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    sub <- template.df[1:40, ]
    run <- function(cutoff) {
        options <- design_options(settings)
        options$cross.dimer <- cutoff
        options$cross.dimer.outer <- cutoff - 2
        design <- function() {
            design_primers_native(sub, "both", settings, 1, Inf, 1, NULL,
                "t", 0, options = options)
        }
        suppressMessages(suppressWarnings(design()))
    }
    lenient <- run(-100)
    strict <- run(-4)
    expect_equal(lenient$report$dimers$swaps, 0)
    d <- strict$report$dimers
    expect_gt(d$before, 0)
    expect_gt(d$swaps, 0)
    # every swap removes at least one bad pair
    expect_lte(d$after, d$before - d$swaps)
    expect_equal(d$swaps, sum(d$attempts$accepted))
    # the report is that of the changed sets
    for (direction in c("fw", "rev")) {
        report <- strict$report[[direction]]
        subsets <- report$subsets
        expect_equal(nrow(subsets), report$size)
        expect_equal(subsets$covered[report$size],
            nrow(template.df[1:40, ]) - length(report$uncovered))
    }
    expect_lte(nrow(strict$opti), nrow(lenient$opti))
    expect_equal(sum(strict$report$pairs$forward & strict$report$pairs$reverse),
        sum(lenient$report$pairs$forward & lenient$report$pairs$reverse))
})

test_that("primers that differ at one position merge into a degenerate one", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    sub <- template.df[1:30, ]
    design <- suppressMessages(suppressWarnings(
        design_primers(sub, "fw", settings)))
    # a primer without ambiguity codes, whichever window the design picked
    plain <- vapply(as.character(design$opti$Forward), sequence_degeneracy,
        numeric(1)) == 1
    skip_if(!any(plain), "the design has only degenerate primers")
    # the merge is judged on what the primers cover; without a limit on the
    # binding, coverage does not depend on how a merge shares the primer
    open <- settings
    conOptions(open)$min_bound <- 0
    set <- design$opti[which(plain)[1], ]
    one <- toupper(as.character(set$Forward))
    letters <- strsplit(one, "")[[1]]
    at <- 8
    letters[at] <- if (letters[at] == "A") "G" else "A"
    two <- paste(letters, collapse = "")
    both <- rbind(set, set)
    both$Forward <- c(one, two)
    options <- design_options(open)
    options$merge.delta <- 100
    result <- design_consolidate(both, "fw", sub, open, 4, options)
    expect_equal(nrow(result$set), 1)
    expect_equal(sequence_degeneracy(as.character(result$set$Forward)), 2)
    # the columns that describe the sequence follow the merge
    expect_equal(result$set$Degeneracy_fw, 2)
    expect_equal(result$set$primer_length_fw, nchar(one))
    before <- sequence_coverage(c(one, two), sub, open, "fw")
    after <- sequence_coverage(as.character(result$set$Forward), sub,
        open, "fw")
    expect_true(all(after[1, ][colSums(before) > 0]))
    # outside delta, or with too little degeneracy allowed: nothing merges
    merged_size <- function(degeneracy, delta) {
        options$merge.delta <- delta
        merged <- design_consolidate(both, "fw", sub, open, degeneracy,
            options)
        nrow(merged$set)
    }
    # a merge whose new variant pairs with another primer is refused: the
    # variant with both changes is the complement of `others`
    cross <- strsplit(one, "")[[1]]
    other_base <- function(base) if (base == "A") "G" else "A"
    cross[12] <- other_base(cross[12])
    cross <- paste(cross, collapse = "")
    both2 <- rbind(set, set)
    second <- strsplit(cross, "")[[1]]
    second[8] <- other_base(strsplit(one, "")[[1]][8])
    both2$Forward <- c(one, paste(second, collapse = ""))
    dna <- Biostrings::DNAString(cross)
    complement <- as.character(Biostrings::reverseComplement(dna))
    energy <- function(x) {
        native_dimer_data(x, rep(complement, length(x)), PCR(settings),
            no.structures = TRUE)$DeltaG
    }
    sources <- energy(as.character(both2$Forward))
    variant <- energy(cross)
    options$cross.dimer <- (variant + max(sources)) / 2
    skip_if(!(variant < max(sources) - 1), "no clear gap in energies")
    refused <- design_consolidate(both2, "fw", sub, open, 4, options,
        others = complement)
    expect_equal(nrow(refused$set), 2)
    free <- design_consolidate(both2, "fw", sub, open, 4, options)
    expect_equal(nrow(free$set), 1)
    options$cross.dimer <- -11
    expect_equal(merged_size(4, -100), 2)
    expect_equal(merged_size(1, 100), 2)
})

test_that("sequences merge to IUPAC codes", {
    expect_equal(merge_sequences("ACGT", "ACTT"), "ACKT")
    expect_equal(merge_sequences("ACGT", "ACGT"), "ACGT")
    expect_equal(sequence_degeneracy("ACKT"), 2)
    expect_equal(sequence_degeneracy("NNAC"), 16)
})

test_that("the result carries a score, binding and off-target data", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    result <- suppressMessages(suppressWarnings(
        design_primers(template.df[1:40, ], "both", settings)))
    score <- result$score
    expect_gte(score$score, 0)
    expect_lte(score$score, 100)
    expect_equal(sum(score$lost), 100 - score$score)
    expect_equal(names(score$components),
        c("coverage", "penalty", "quality"))
    binding <- result$report$binding
    expect_gte(binding$perfect, 0)
    expect_lte(binding$perfect, 1)
    expect_lt(binding$median_energy, -11 + 1e-9)
    expect_lte(binding$energy_range[1], binding$median_energy)
    expect_gte(binding$energy_range[2], binding$median_energy)
    expect_gte(binding$weak, 0)
    off <- result$report$off_target
    expect_equal(sum(off$primers$sites), off$sites)
    expect_equal(nrow(off$primers), nrow(result$opti))
    expect_true(is.numeric(result$report$dimers$final))
})

test_that("progress is reported to the caller", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    steps <- character(0)
    callback <- function(amount, detail, mode) {
        assign("steps", c(steps, detail), envir = parent.env(environment()))
    }
    sub <- template.df[1:20, ]
    run <- function() {
        design_primers(sub, "fw", settings, updateProgress = callback)
    }
    suppressMessages(suppressWarnings(run()))
    expect_true(length(steps) >= 3)
    expect_true("Final checks" %in% steps)
})

test_that("uncovered templates come with a reason and advice", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    sub <- template.df[1:30, ]
    # primers from other templates cannot bind within the allowed mismatches
    other <- template.df[100:140, ]
    lengths <- filters(settings)$primer_length
    region <- conOptions(settings)$allowed_region_definition
    initial <- function() {
        get_initial_primers("t", other, lengths, "fw", region, max.degen = 1,
            cluster.mismatches = 2)
    }
    candidates <- suppressMessages(initial())
    options <- design_options(settings)
    prep <- design_prepare(sub, "fw", candidates, settings, Inf, options)
    explained <- with_gate(options$gate, settings,
        design_explain(prep, 1:5, sub, options))
    expect_equal(nrow(explained), 5)
    known <- c("not selected", "rejected by a limit", "binding too weak",
        "no candidate binds")
    expect_true(all(explained$reason %in% known))
    expect_true(all(nzchar(explained$advice)))
    expect_null(design_explain(prep, integer(0), sub, options))
})

test_that("the design summary has the same sections for every design", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    result <- suppressMessages(suppressWarnings(
        design_primers(template.df[1:30, ], "both", settings)))
    lines <- design_summary(result, quiet = TRUE)
    expect_equal(lines[1], "Design summary")
    expect_true(all(c("Coverage", "Primer set", "Quality") %in% lines))
    for (name in c("Score", "Templates covered", "Not covered",
        "Forward primers", "Reverse primers", "Melting temperature",
        "Perfect matches", "Free energy at 37", "Cross dimers",
        "Off-target sites")) {
        expect_equal(sum(grepl(paste0("^  ", name, ".* {2,}"), lines)), 1, info = name)
    }
    expect_equal(sum(grepl("^  Binding", lines)), 1)
    expect_false(any(grepl("^  Reverse primers +-", lines)))
    classes <- result$report$binding$annealing
    expect_identical(
        classes$strong + classes$medium + classes$weak + classes$unknown,
        sum(result$report$pairs$forward & result$report$pairs$reverse &
            result$report$pairs$amplicon_ok))
    expect_equal(sum(grepl("Outside the templates +not checked", lines)), 1)
    shown <- design_summary(result)
    expect_s3_class(shown, "design_summary")
    expect_identical(shown$lines, lines)
    expect_output(print(shown), "Design summary")
    # one direction: the other row stays, without a value
    one <- suppressMessages(suppressWarnings(
        design_primers(template.df[1:30, ], "fw", settings)))
    lines <- design_summary(one, quiet = TRUE)
    expect_equal(length(lines[grepl("^  Reverse primers +-$", lines)]), 1)
    expect_equal(length(grep("^  Off-target sites", lines)), 1)
})

test_that("half of a perfect site is bound at the melting temperature", {
    use_ippolito()
    pcr <- PCR(settings)
    primer <- "ACGTGCAGCTGGTGCAGTC"
    melting <- native_melting_temperatures(primer, pcr)$lowest
    energy <- native_duplex_energies(primer, primer, pcr, melting)
    concentration <- pcr_concentrations(pcr)[6]
    expect_equal(fraction_bound(energy, melting, concentration), 0.5,
        tolerance = 0.01)
})

test_that("a set keeps no factor levels of the other candidates", {
    set <- data.frame(ID = factor("b", levels = c("a", "b")),
        Identifier = factor("2fw", levels = c("1fw", "2fw")))
    kept <- drop_candidate_levels(set)
    expect_equal(levels(kept$ID), "b")
    expect_equal(levels(kept$Identifier), "2fw")
})

test_that("a design beyond the tested size says so", {
    expect_silent(check_template_count(5000))
    expect_warning(check_template_count(5001), "tested up to 5000")
})

test_that("a design too large for the core stops with what to change", {
    # 5,000 templates take 79 words of 8 bytes for each candidate
    expect_equal(check_coverage_size(1000, 5000), 1000 * 79 * 8)
    expect_error(check_coverage_size(4e6, 5000), "Shorten the allowed binding")
})

test_that("a design that exceeds its timeout stops and says where", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    run <- function() {
        design_primers(template.df[1:5, ], "fw", settings, timeout = 1e-6)
    }
    expect_error(suppressMessages(run()), "within the timeout")
    left <- design_deadline(Inf)
    expect_equal(left("any step"), Inf)
})

test_that("only pairs that can merge within the limit are considered", {
    set.seed(5)
    random <- function() {
        bases <- sample(c("A", "C", "G", "T", "R"), sample(4:5, 1),
            replace = TRUE, prob = c(4, 4, 4, 4, 1))
        paste(bases, collapse = "")
    }
    sequences <- replicate(60, random())
    for (max.degen in c(1, 2, 4, 16)) {
        all <- utils::combn(length(sequences), 2)
        all <- all[, nchar(sequences[all[1, ]]) == nchar(sequences[all[2, ]])]
        within <- apply(all, 2, function(k) {
            merged <- merge_sequences(sequences[k[1]], sequences[k[2]])
            sequence_degeneracy(merged) <= max.degen
        })
        found <- merge_candidates(sequences, max.degen)
        key <- function(p) paste(p[1, ], p[2, ])
        # none is missed, and the order is that of all pairs
        if (max.degen > 1) {
            expect_true(all(key(all[, within, drop = FALSE]) %in% key(found)))
            expect_equal(key(found), key(all)[key(all) %in% key(found)])
        } else {
            expect_equal(ncol(found), 0)
        }
    }
})

test_that("a design and an evaluation print nothing to the console", {
    use_ippolito()
    templates <- template.df[1:6, ]
    templates$Allowed_Start_fw <- 1L
    templates$Allowed_End_fw <- 60L
    templates$Allowed_Start_rev <- 1L
    templates$Allowed_End_rev <- 60L
    printed <- utils::capture.output({
        result <- suppressMessages(suppressWarnings(
            design_primers(templates, "fw", settings, check = "none")))
        evaluated <- suppressMessages(suppressWarnings(
            evaluate_set(result$opti, templates, settings, check = "none")))
    })
    expect_length(printed, 0)
})

test_that("the log of a design says how many templates the primers cover", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    log <- character()
    result <- suppressWarnings(withCallingHandlers(
        design_primers(template.df[1:30, ], "fw", settings),
        message = function(m) {
            log <<- c(log, conditionMessage(m))
            invokeRestart("muffleMessage")
        }))
    line <- grep("they cover", log, value = TRUE)
    expect_length(line, 1)
    ratio <- as.numeric(get_cvg_ratio(result$opti, template.df[1:30, ]))
    covered <- sum(ratio * 30)
    expect_match(line, paste0("cover ", round(covered), " of 30 templates"))
    expect_false(any(grepl("can be covered", log)))
})

test_that("the weight of the binding quality falls as the set grows", {
    use_ippolito()
    options <- design_options(settings)
    expect_equal(options$weight.from, 30L)
    expect_equal(options$weight.to, 50L)
    size <- c(1, 29, 30, 40, 50, 90)
    beta <- vapply(size, design_beta, numeric(1), options = options)
    expect_equal(beta, options$beta * c(1, 1, 1, 0.5, 0, 0))
})

# selections that give sets of the sizes `size` with the weight given, one for
# each window, and record the weights that were asked for
fake_selection <- function(size, covered = 100) {
    asked <- numeric(0)
    select <- function(beta) {
        asked <<- c(asked, beta)
        lapply(size(beta), function(n) {
            list(set = seq_len(n), covered = seq_len(100) <= covered,
                coverable = 100, stop = "complete")
        })
    }
    list(select = select, asked = function() asked)
}

test_that("many templates: a large set is selected on coverage only", {
    options <- design_options()
    large <- fake_selection(function(beta) c(60, 55))
    found <- design_reweigh(large$select, options, 1, 0L, coverage.first = TRUE)
    expect_equal(large$asked(), 0)
    expect_equal(vapply(found, function(r) r$beta, numeric(1)), c(0, 0))
    expect_true(is.na(found[[1]]$first_size))
    expect_no_match(large_set_note(found[[1]], options$beta), "instead of")
    # the primers of the other direction count
    large <- fake_selection(function(beta) 20)
    design_reweigh(large$select, options, 1, 40L, coverage.first = TRUE)
    expect_equal(large$asked(), 0)
})

test_that("many templates: a set of 40 primers on coverage alone stands", {
    options <- design_options()
    expect_equal(options$coverage.first.primers, 40L)
    at.limit <- fake_selection(function(beta) 40)
    design_reweigh(at.limit$select, options, 1, 0L, coverage.first = TRUE)
    expect_equal(at.limit$asked(), 0)
    below <- fake_selection(function(beta) 39)
    design_reweigh(below$select, options, 1, 0L, coverage.first = TRUE)
    expect_equal(below$asked()[1:2], c(0, options$beta))
})

test_that("many templates: a small set is selected with the full weight too", {
    options <- design_options()
    small <- fake_selection(function(beta) 10)
    found <- design_reweigh(small$select, options, 1, 0L, coverage.first = TRUE)
    expect_equal(small$asked(), c(0, options$beta))
    expect_equal(found[[1]]$beta, options$beta)
    # one window of two is small, and the large one gets the coverage result
    mixed <- fake_selection(function(beta) {
        if (beta > 0) c(64, 12) else c(55, 10)
    })
    found <- design_reweigh(mixed$select, options, 1, 0L, coverage.first = TRUE)
    expect_equal(mixed$asked(), c(0, options$beta))
    expect_equal(lengths(lapply(found, function(r) r$set)), c(55L, 12L))
    expect_equal(found[[1]]$first_size, 64L)
    expect_match(large_set_note(found[[1]], options$beta),
        "instead of 64 primers")
    # between the two thresholds there is a selection with the weight between
    between <- fake_selection(function(beta) if (beta > 1.5) 40 else 36)
    found <- design_reweigh(between$select, options, 1, 0L,
        coverage.first = TRUE)
    expect_equal(between$asked(), c(0, options$beta, 1))
    # a large set that does not reach the required coverage
    short <- fake_selection(function(beta) 60, covered = 90)
    design_reweigh(short$select, options, 1, 0L, coverage.first = TRUE)
    expect_equal(short$asked(), c(0, options$beta))
})

test_that("few templates: the full weight comes first, as for any set", {
    options <- design_options()
    expect_equal(options$coverage.first.templates, 5000L)
    small <- fake_selection(function(beta) 10)
    design_reweigh(small$select, options, 1, 0L)
    expect_equal(small$asked(), options$beta)
    large <- fake_selection(function(beta) 60)
    found <- design_reweigh(large$select, options, 1, 0L)
    expect_equal(large$asked(), c(options$beta, 0))
    expect_equal(found[[1]]$first_size, 60L)
})

test_that("a set below the first threshold is designed as before", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    log <- character()
    result <- suppressWarnings(withCallingHandlers(
        design_primers(template.df[1:30, ], "fw", settings),
        message = function(m) {
            log <<- c(log, conditionMessage(m))
            invokeRestart("muffleMessage")
        }))
    expect_lt(nrow(result$opti), 20)
    expect_false(any(grepl("A large set", log)))
    changed <- design_options(settings)
    changed$weight.from <- 1000L
    changed$weight.to <- 2000L
    same <- suppressWarnings(suppressMessages(design_primers_native(
        template.df[1:30, ], "fw", settings, 1, Inf, 16, options = changed)))
    expect_equal(as.character(same$opti$Forward),
        as.character(result$opti$Forward))
})

test_that("a large set is designed with more weight on coverage", {
    dir <- system.file("extdata", "showcase", package = "openPrimeR")
    skip_if(!nzchar(dir))
    templates <- suppressWarnings(suppressMessages(read_templates(
        file.path(dir, "Mus_musculus_IGHV_templates.fasta"))))
    regions <- regions_from_annotation(
        file.path(dir, "Mus_musculus_IGHV_regions.gff3"), "signal_peptide")
    templates <- suppressMessages(
        assign_binding_regions(templates, regions = regions))
    path <- system.file("extdata", "settings", "A_Taq_PCR_design.xml",
        package = "openPrimeR")
    settings <- suppressMessages(read_settings(path))
    run <- function(options) {
        suppressWarnings(suppressMessages(design_primers_native(
            templates, "fw", settings, 1, Inf, 16, options = options)))
    }
    covered <- function(r) {
        evaluated <- suppressWarnings(suppressMessages(
            evaluate_set(r$opti, templates, settings, check = "none")))
        sum(template_coverage(evaluated)$covered)
    }
    # the mouse set has about 28 primers: the weight falls from 14 primers here
    early <- design_options(settings)
    early$weight.from <- 14L
    early$weight.to <- 28L
    off <- design_options(settings)
    off$weight.from <- 1000L
    off$weight.to <- 2000L
    now <- run(early)
    before <- run(off)
    # the mouse set needs about 28 primers once binding counts at the annealing
    # temperature: more weight on coverage cannot make it smaller, only no larger
    expect_lte(nrow(now$opti), nrow(before$opti))
    expect_gte(covered(now), covered(before))
})

test_that("a set too large for one reaction warns and is divided", {
    use_ippolito()
    template.df <- leader_templates(template.df)
    options <- design_options(settings)
    options$max.per.reaction <- 2L
    warned <- character()
    suppressMessages(withCallingHandlers(
        result <- design_primers_native(template.df[1:30, ], "fw", settings, 1, Inf, 16,
            options = options),
        warning = function(w) {
            warned <<- c(warned, conditionMessage(w))
            invokeRestart("muffleWarning")
        }))
    expect_true(any(grepl("of one reaction (max_primers_per_reaction)", warned,
        fixed = TRUE)))
    expect_true(all(table(result$pools$primers$pool) <= 2))
})

test_that("the correspondence of primers and templates needs no column", {
    use_ippolito()
    checked <- suppressWarnings(suppressMessages(
        check_constraints(primer.df[1:4, ], template.df, settings)))
    expect_true(check_correspondence(checked, template.df))
    bare <- checked
    bare$Covered_Seqs <- NULL
    expect_true(check_correspondence(bare, template.df))
    expect_false(check_correspondence(bare, template.df[1:10, ]))
})

test_that("the window goes by coverage, the target range, then size", {
    windows <- data.frame(from = c(56, 59, 61), to = c(61, 64, 66))
    target <- c(min = 61, max = 71)
    expect_equal(openPrimeR:::window_overlap(windows, target), c(0, 0.6, 1))
    expect_equal(openPrimeR:::window_overlap(windows, NULL), c(1, 1, 1))
    run <- function(covered, size, cost) {
        list(covered = covered, set = seq_len(size), cost = cost)
    }
    all_covered <- rep(TRUE, 4)
    # equal coverage: the window in the range wins although it needs a primer
    one <- run(all_covered, 3, 1)
    explored <- list(list(one, one, run(all_covered, 4, 2)))
    best <- openPrimeR:::design_best_window
    expect_equal(best(explored, 3, windows, target), 3)
    # without a target the fewest primers, then the cost, decide as before
    expect_equal(best(explored, 3, windows, NULL), 1)
    # a window that covers more templates wins whatever its position
    partial <- run(c(TRUE, TRUE, FALSE, FALSE), 3, 1)
    most <- run(c(TRUE, TRUE, TRUE, FALSE), 3, 1)
    more <- list(list(partial, one, most))
    expect_equal(best(more, 3, windows, target), 2)
})

test_that("the melting windows reach the highest candidates", {
    tm <- c(50.3, 60.4)
    prep <- list(melting = data.frame(lowest = tm, highest = tm))
    use_ippolito()
    windows <- design_windows(list(prep), settings)
    expect_gte(max(windows$to), 60.4)
})

test_that("scoring with no penalised property works", {
    use_ippolito()
    minimal <- settings
    constraints(minimal) <- constraints(minimal)["primer_length"]
    forward <- as.character(primer.df$Forward)[1:3]
    expect_no_error(primer_deviations(forward, minimal))
})

test_that("the dimers that stay are listed with what dropping would lose", {
    use_ippolito()
    pcr <- openPrimeR:::PCR(settings)
    # the second primer pairs with the 5' part of the first
    sequences <- list(fw = c("gcggcagcgcaaaaaaaa", "gcgctgccgc",
            "atatatatatatatatat"))
    pairs <- openPrimeR:::dimer_pairs(sequences, pcr)
    left <- openPrimeR:::dimer_leftovers(pairs, sequences,
        c("p1", "p2", "p3"), c(7, 0, 2), pcr, -11)
    expect_equal(left$primer_a, "p1")
    expect_equal(left$primer_b, "p2")
    expect_equal(c(left$lost_a, left$lost_b), c(7, 0))
    # only the second primer's 3' end is paired in the strongest structure
    expect_equal(left$end_b, left$energy, tolerance = 1e-6)
    expect_gt(left$end_a, left$energy + 5)
    # a warning for the primer whose 3' end is paired below the cutoff only
    lines <- openPrimeR:::dimer_lines(left, -11)
    expect_length(lines, 3)
    expect_match(lines[1], "p1 with p2")
    expect_match(lines[2], "WARNING: the polymerase can extend p2")
    expect_match(lines[3], "first primer 7, second 0")
    expect_length(openPrimeR:::dimer_lines(left, left$energy - 1), 2)
    none <- openPrimeR:::dimer_leftovers(pairs, sequences,
        c("p1", "p2", "p3"), c(7, 0, 2), pcr, -100)
    expect_equal(nrow(none), 0)
    expect_length(openPrimeR:::dimer_lines(none, -100), 0)
})

test_that("the summary lists the off-target primers that stay (P01-10)", {
    primers <- data.frame(primer = c("a", "b", "c"), sites = c(2L, 0L, 5L),
        strongest = c(-12.4, NA, -10.1), templates = c(3L, 0L, 7L),
        product.templates = c(1L, 0L, 2L), competing.templates = c(0L, 0L, 4L),
        penalty = c(0.5, 0, 2), stringsAsFactors = FALSE)
    lines <- off_target_lines(list(primers = primers), c(4, 1, 0))
    expect_match(lines[1], "Off-target primers that stay")
    # the worst first, a primer without penalty is not listed
    shown <- grep("^  [a-c]: ", lines, value = TRUE)
    expect_length(shown, 2)
    expect_match(shown[1], "^  c: 5 sites down to -10.1 kcal/mol on 7 templates")
    expect_match(shown[1], "4 where it competes")
    expect_match(shown[1], "templates lost if dropped: 0")
    expect_match(shown[2], "templates lost if dropped: 4")
    expect_true(any(grepl("lowers the yield", lines)))
    primers$penalty <- 0
    expect_length(off_target_lines(list(primers = primers), c(4, 1, 0)), 0)
    expect_length(off_target_lines(NULL, integer(0)), 0)
})

# a design whose time is over at the given step
design_until <- function(step, ...) {
    reached <- FALSE
    testthat::local_mocked_bindings(
        design_deadline = function(timeout) {
            function(name) {
                reached <<- reached || name == step
                if (reached) {
                    stop(structure(class = c("openPrimeR_timeout", "error",
                        "condition"), list(message = name, call = NULL)))
                }
                Inf
            }
        },
        .package = "openPrimeR"
    )
    design_primers(..., timeout = 5)
}

test_that("a design returns its set if the time is over after the selection", {
    use_ippolito()
    template.df <- leader_templates(template.df)[1:30, ]
    full <- suppressWarnings(suppressMessages(
        design_primers(template.df, "fw", settings)))
    expect_null(full$report$timeout)
    for (step in c("final selection", "cross dimer repair",
        "merging of primers", "evaluation of the set", "binding strength",
        "annotation of the set")) {
        found <- capture_warnings(made <- suppressMessages(
            design_until(step, template.df, "fw", settings)))
        expect_true(any(grepl("timeout of 5 seconds", found)), info = step)
        expect_gt(nrow(made$opti), 0)
        expect_true(step %in% made$report$timeout$skipped, info = step)
        text <- gsub("\\s+", " ", paste(capture.output(print(made)),
            collapse = " "))
        expect_match(text, "steps were skipped", info = step)
        expect_output(design_summary(made), "Templates covered +[0-9]+ of 30")
        # the set can be evaluated afterwards
        later <- suppressWarnings(suppressMessages(
            check_constraints(made$opti, template.df, settings)))
        expect_gt(sum(later$primer_coverage), 0)
    }
    expect_match(paste(design_summary(made, quiet = TRUE), collapse = "\n"),
        "Cross dimers +[0-9]+ below")
    expect_error(suppressWarnings(suppressMessages(
        design_until("selection", template.df, "fw", settings))), "selection")
})

test_that("a design for both directions keeps its sets after the timeout", {
    use_ippolito()
    template.df <- template.df[1:20, ]
    made <- suppressWarnings(suppressMessages(
        design_until("cross dimer repair", template.df, "both", settings)))
    expect_true(all(c("fw", "rev") %in% made$opti$Direction))
    expect_output(design_summary(made), "not checked")
})

test_that("merging stops at the deadline and keeps what it merged", {
    use_ippolito()
    template.df <- leader_templates(template.df)[1:30, ]
    set <- suppressWarnings(suppressMessages(design_primers(template.df, "fw",
        settings, max.degen = 1)))$opti[1, ]
    # two primers that differ in one base can be merged
    twin <- set
    first <- substr(set$Forward, 1, 1)
    substr(twin$Forward, 1, 1) <- if (toupper(first) == "A") "g" else "a"
    pair <- openPrimeR:::my_rbind(set, twin)
    options <- design_options(settings)
    merge <- function(out_of_time) {
        openPrimeR:::design_consolidate(pair, "fw", template.df, settings, 16,
            options, out_of_time = out_of_time)
    }
    now <- merge(function() TRUE)
    expect_true(now$stopped)
    expect_equal(nrow(now$set), 2)
    expect_false(merge(function() FALSE)$stopped)
})

test_that("the result of a design goes into the next steps as it is", {
    use_ippolito()
    templates <- leader_templates(template.df)[1:20, ]
    result <- suppressWarnings(suppressMessages(
        design_primers(templates, "fw", settings, max.degen = 1)))
    expect_s4_class(result$templates, "Templates")
    expect_s4_class(result$settings, "DesignSettings")
    expect_equal(nrow(result$templates), 20)
    quiet <- function(x) suppressWarnings(suppressMessages(x))
    # evaluation: the same as with the parts
    again <- quiet(check_constraints(result))
    parts <- quiet(check_constraints(result$opti, templates, settings))
    expect_equal(again$primer_coverage, parts$primer_coverage)
    expect_equal(template_coverage(quiet(evaluate_set(result)))$covered,
        template_coverage(quiet(evaluate_set(result$opti, templates,
            settings)))$covered)
    expect_s4_class(quiet(filter_primers(result)), "Primers")
    # templates and settings that are given win
    other <- quiet(check_constraints(result, templates[1:5, ]))
    expect_equal(length(other$primer_coverage), nrow(result$opti))
    # files
    csv <- tempfile(fileext = ".csv")
    write_primers(result, csv)
    expect_equal(nrow(read_primers(csv)), nrow(result$opti))
    fasta <- tempfile(fileext = ".fasta")
    write_templates(result, fasta)
    expect_equal(nrow(read_templates(fasta)), 20)
    # plots
    expect_s3_class(quiet(plot_template_cvg(result)), "ggplot")
    expect_s3_class(quiet(plot_primer_binding_regions(result)), "ggplot")
    expect_s3_class(quiet(plot_constraint(result)), "ggplot")
    expect_s3_class(quiet(plot_constraint_fulfillment(result)), "ggplot")
    # a result without primers says so
    empty <- result
    empty$opti <- NULL
    expect_error(check_constraints(empty), "no primers")
})

test_that("a report is made from the design result alone", {
    skip_unless_integration()
    skip_if_not(all(openPrimeR:::check_report_deps()), "Pandoc missing")
    use_ippolito()
    templates <- leader_templates(template.df)[1:20, ]
    result <- suppressWarnings(suppressMessages(
        design_primers(templates, "fw", settings, max.degen = 1)))
    file <- tempfile(fileext = ".html")
    suppressWarnings(suppressMessages(create_report(result, file)))
    text <- readLines(file, warn = FALSE)
    expect_equal(sum(grepl("Binding is searched only in the templates", text)), 1)
    expect_true(file.exists(file))
})

test_that("designed primers have readable names and their origin in columns", {
    use_ippolito()
    result <- small_design(30, "both")
    primers <- result$opti
    ids <- as.character(primers$ID)
    expect_false(anyDuplicated(ids) > 0)
    expect_false(any(grepl("[|:]", ids)))
    expect_true(all(grepl("^[A-Za-z0-9._-]+_(fw|rev)_[0-9]{2,}$", ids)))
    tag <- sub(".*_(fw|rev)_[0-9]+$", "\\1", ids)
    expect_equal(tag[primers$Direction != "both"],
        as.character(primers$Direction[primers$Direction != "both"]))
    expect_true(all(c("Origin_Template", "Origin_Start", "Origin_End") %in%
        names(primers)))
    expect_true(all(primers$Origin_End >= primers$Origin_Start))
    expect_true(all(primers$Origin_Template %in% template.df$ID))
    # the names survive writing and reading
    for (extension in c("csv", "fasta")) {
        file <- tempfile(fileext = paste0(".", extension))
        write_primers(primers, file)
        expect_equal(as.character(read_primers(file)$ID), ids,
            info = extension)
    }
})

test_that("the design summary gives the size of the set and the selection", {
    result <- small_design(30, "fw")
    lines <- design_summary(result, quiet = TRUE)
    forward <- grep("Forward primers", lines, value = TRUE)
    expect_match(forward, sprintf("%d ", nrow(result$opti)))
    sections <- openPrimeR:::summary_sections(result)
    expect_equal(sections$primers$fw$size, nrow(result$opti))
    expect_gte(sections$primers$fw$selected, sections$primers$fw$size)
})

test_that("template_coverage() names the templates that the summary counts", {
    use_ippolito()
    for (direction in c("fw", "both")) {
        result <- small_design(40, direction)
        classes <- result$report$binding$annealing
        table <- template_coverage(result$opti)
        counts <- table(factor(table$binding,
            levels = c("strong", "medium", "weak")))
        expect_equal(as.vector(counts),
            c(classes$strong, classes$medium, classes$weak))
        expect_true(all(is.na(table$bound[!table$covered])))
        expect_false(anyNA(table$bound[table$covered]))
        medium <- table$template[table$covered & table$bound < 0.9]
        html <- openPrimeR:::report_medium_html(result$opti)
        expect_equal(html == "", length(medium) == 0)
        for (id in medium) {
            expect_match(html, openPrimeR:::html_escape(as.character(id)),
                fixed = TRUE)
        }
    }
})

test_that("off-target sites of partners do not lower the score", {
    use_ippolito()
    settings <- use_settings(settings)
    options <- openPrimeR:::design_options(settings)
    primers <- primer.df[1:2, ]
    binding <- list(covered = c(TRUE, TRUE), mean_quality = NA_real_)
    term <- function(off) {
        openPrimeR:::design_score(primers, template.df, settings, options,
            binding, list(), list(energy = numeric(0)),
            list(primers = off))$extra[["off_target"]]
    }
    own <- data.frame(penalty = c(2, 2))
    expect_gt(term(own), 0)
    with <- data.frame(penalty = c(2, 2, 9), partner = c(FALSE, FALSE, TRUE))
    expect_equal(term(with), term(own))
})
