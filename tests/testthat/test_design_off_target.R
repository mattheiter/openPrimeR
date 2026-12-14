context("Off-target penalty of the design")

# templates that share a region to design on; `behind` is appended after a
# spacer, outside the allowed region
shared_templates <- function(behind = "", count = 6) {
    set.seed(7)
    random <- function(n) {
        paste(sample(c("a", "c", "g", "t"), n, replace = TRUE), collapse = "")
    }
    region <- random(70)
    sequences <- vapply(seq_len(count), function(i) {
        paste0(region, random(150), behind, random(40))
    }, character(1))
    path <- tempfile(fileext = ".fasta")
    on.exit(unlink(path))
    writeLines(c(rbind(paste0(">t", seq_len(count)), sequences)), path)
    templates <- suppressWarnings(suppressMessages(read_templates(path)))
    assign_binding_regions(templates, regions = c(1, 70),
        expressed.rev = FALSE)
}

design <- function(templates, off.target) {
    data(Ippolito, envir = environment())
    run <- function() {
        design_primers(templates, "fw", settings, max.degen = 1,
            off.target = off.target)
    }
    suppressMessages(suppressWarnings(run()))
}

test_that("a primer that can amplify off target is replaced", {
    plain <- design(shared_templates(), TRUE)
    expect_equal(plain$report$off_target$repair$flagged.before, 0)
    chosen <- tolower(as.character(plain$opti$Forward))
    expect_length(chosen, 1)
    # the other strand of the chosen primer's site, further along
    templates <- shared_templates(openPrimeR:::core_reverse_complement(chosen))
    swapped <- design(templates, TRUE)
    repair <- swapped$report$off_target$repair
    expect_equal(repair$flagged.before, 1)
    expect_equal(repair$flagged.after, 0)
    expect_equal(repair$swaps, 1)
    expect_false(tolower(as.character(swapped$opti$Forward)) == chosen)
    expect_equal(swapped$report$off_target$primers$penalty, 0)
    # coverage and size are kept
    expect_equal(nrow(swapped$opti), 1)
    expect_length(swapped$report$fw$uncovered, 0)
    # the penalty of the primer that was kept is what the set would score
    data(Ippolito)
    kept <- openPrimeR:::set_score(plain$opti, templates, settings)
    expect_gt(kept$extra[["off_target"]], 0)
    expect_gt(swapped$report$score$score, kept$score)
})

test_that("off.target = FALSE leaves off-target binding out entirely", {
    plain <- design(shared_templates(), TRUE)
    chosen <- tolower(as.character(plain$opti$Forward))
    templates <- shared_templates(openPrimeR:::core_reverse_complement(chosen))
    off <- design(templates, FALSE)
    # no repair: the primer with the off-target site stays
    expect_equal(tolower(as.character(off$opti$Forward)), chosen)
    expect_null(off$report$off_target)
    expect_equal(off$report$score$extra[["off_target"]], 0)
    expect_true(any(grepl("Off-target sites +not checked",
        design_summary(off, quiet = TRUE))))
    # the score is that of the set without the term
    expect_equal(off$score$score, plain$score$score)
    expect_error(design(templates, NA), "off.target")
})

test_that("repair.off.target is deprecated; FALSE switches it off", {
    data(Ippolito)
    old <- suppressMessages(suppressWarnings(design_primers(
        shared_templates(), "fw", settings, max.degen = 1,
        repair.off.target = FALSE)))
    expect_null(old$report$off_target)
    run <- function() {
        design_primers(shared_templates(), "fw", settings, max.degen = 1,
            repair.off.target = FALSE)
    }
    expect_warning(suppressMessages(run()), "deprecated")
})

test_that("the sites that count are those of the products of the core", {
    data(Ippolito)
    templates <- template.df[1:25, ]
    cut <- function(i, from) substr(templates$Sequence[i], from, from + 11)
    forward <- c(cut(1, 1), cut(2, 40), cut(3, 90))
    reverse <- openPrimeR:::core_reverse_complement(c(cut(4, 60), cut(5, 200)))
    primers <- data.frame(ID = paste0("p", 1:5),
        Forward = c(forward, "", ""), Reverse = c("", "", "", reverse),
        stringsAsFactors = FALSE)
    found <- openPrimeR:::core_off_targets(primers, templates, 3,
        max.free.energy = NA, max.product.length = 400)
    sites <- found$sites
    table <- openPrimeR:::off_target_table(sites)
    rows <- openPrimeR:::off_target_products(table, table, 400)
    expected <- sites[sites$binds & sites$in_product & !sites$on_target, ]
    key <- function(slot, template) sort(unique(paste(slot, template)))
    expect_gt(nrow(expected), 0)
    expect_equal(key(rows$slot, rows$template),
        key(expected$primer, expected$template))
})

test_that("a trial gives the penalty of the set with the candidate in place", {
    data(Ippolito)
    templates <- template.df[1:25, ]
    options <- openPrimeR:::design_options()
    strands <- openPrimeR:::core_prepare_templates(templates)
    cut <- function(i, from) {
        tolower(substr(templates$Sequence[i], from, from + 17))
    }
    set <- c(cut(1, 1), cut(2, 40), cut(3, 90))
    others <- c(cut(4, 5), cut(5, 120))
    search <- function(sequences) {
        openPrimeR:::off_target_sites(sequences, rep(FALSE, length(sequences)),
            strands, settings, options)
    }
    total <- function(sequences) {
        rows <- openPrimeR:::off_target_rows(search(sequences), TRUE,
            options$off.target.length, options$off.target)
        sum(openPrimeR:::off_target_by_primer(rows, 25,
                options$off.target.margin)$penalty)
    }
    new <- search(others)
    new$candidate <- new$slot
    sites <- search(set)
    rows <- openPrimeR:::off_target_rows(sites, TRUE,
        options$off.target.length, options$off.target)
    trials <- openPrimeR:::off_target_trials(sites, rows, 2L, new, 2, TRUE,
        25, options)
    expect_equal(trials$totals, c(total(replace(set, 2, others[1])),
            total(replace(set, 2, others[2]))))
    expect_gt(max(trials$totals), 0)
})

test_that("the trials of many candidates agree with sets built anew", {
    data(Ippolito)
    templates <- template.df[1:40, ]
    options <- openPrimeR:::design_options()
    options$off.target <- -5
    strands <- openPrimeR:::core_prepare_templates(templates)
    cut <- function(i, from) {
        tolower(substr(templates$Sequence[i], from, from + 11))
    }
    flip <- openPrimeR:::core_reverse_complement
    set <- c(cut(1, 1), cut(2, 40), flip(cut(3, 90)), flip(cut(4, 200)))
    others <- c(cut(5, 5), cut(6, 120), cut(7, 60), cut(8, 150), cut(9, 30))
    search <- function(sequences, reverse) {
        openPrimeR:::off_target_sites(sequences, reverse, strands, settings,
            options)
    }
    reverse <- c(FALSE, FALSE, TRUE, TRUE)
    rows_of <- function(sites) {
        openPrimeR:::off_target_rows(sites, FALSE, options$off.target.length,
            options$off.target)
    }
    total <- function(rows) {
        sum(openPrimeR:::off_target_by_primer(rows, 40,
                options$off.target.margin)$penalty)
    }
    sites <- search(set, reverse)
    new <- search(others, rep(FALSE, length(others)))
    new$candidate <- new$slot
    for (slot in 1:2) {
        trials <- openPrimeR:::off_target_trials(sites, rows_of(sites), slot,
            new, length(others), FALSE, 40, options)
        anew <- lapply(others, function(x) {
            rows_of(search(replace(set, slot, x), reverse))
        })
        expect_equal(trials$totals, vapply(anew, total, numeric(1)))
        # the rows kept after a swap are those of the new set
        kept <- rbind(trials$fixed,
            trials$added[trials$added$candidate == 2, names(trials$fixed)])
        key <- function(x) {
            sort(paste(x$slot, x$partner, x$template, x$energy, x$gap))
        }
        expect_equal(key(kept), key(anew[[2]]))
    }
    expect_gt(total(rows_of(sites)), 0)
})

test_that("the pairs after a dropped primer are those of the smaller set", {
    data(Ippolito)
    pcr <- openPrimeR:::PCR(settings)
    sequences <- list(fw = tolower(substr(template.df$Sequence[1:4], 1, 18)),
        rev = tolower(substr(template.df$Sequence[5:7], 60, 77)))
    pairs <- openPrimeR:::dimer_pairs(sequences, pcr)
    for (drop in list(list("fw", 2L), list("fw", 4L), list("rev", 1L))) {
        smaller <- sequences
        smaller[[drop[[1]]]] <- smaller[[drop[[1]]]][-drop[[2]]]
        got <- openPrimeR:::drop_dimer_pairs(pairs, drop[[1]], drop[[2]])
        expect_equal(got, openPrimeR:::dimer_pairs(smaller, pcr))
    }
})

test_that("a site counts against its primer only if it competes", {
    # two sites of one primer: forward and, 100 bases on, the other strand
    sites <- function(on, off) {
        data.frame(slot = 1L, template = 1L, plus = c(TRUE, FALSE),
            start = c(1L, 200L), end = c(18L, 217L),
            on_target = c(TRUE, FALSE), own = c(TRUE, FALSE),
            energy = c(on, off))
    }
    penalty <- function(on, off) {
        rows <- openPrimeR:::off_target_rows(sites(on, off), FALSE, 3000L, -9)
        openPrimeR:::off_target_by_primer(rows, 10)
    }
    # the same off-target free energy against a weak and a strong primer
    expect_equal(penalty(-12, -10)$gap, 2)
    expect_gt(penalty(-11, -10)$penalty, penalty(-12, -10)$penalty)
    none <- penalty(-15, -10)
    expect_equal(none$penalty, 0)
    expect_equal(c(none$templates, none$competing), c(1, 0))
    # without a site on target below the cutoff the cutoff stands for it
    lone <- sites(-14, -10)
    lone$on_target[1] <- FALSE
    rows <- openPrimeR:::off_target_rows(lone, FALSE, 3000L, -9)
    expect_true(all(rows$gap == rows$energy + 9))
})
