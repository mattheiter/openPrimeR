# Coverage statistics without per-event loops (ticket E5-06).

context("Coverage statistics")

reference <- function() {
    readRDS(testthat::test_path("reference", "v1_accessors.rds"))
}

counts_dropped <- function(stats) {
    stats[, !grepl("^N_primer", colnames(stats)), drop = FALSE]
}

# The stored results were made in an English locale; the order of groups and
# templates is now the byte order, the same on every platform. The content of
# the results is compared, in a fixed order.
as_set <- function(x) {
    sorted <- function(i) paste(sort(as.integer(i)), collapse = ",")
    vapply(strsplit(x, ",", fixed = TRUE), sorted, "")
}

by_key <- function(x) {
    keys <- list(as.character(x$Primer), as.character(x$Template),
        x$Position, x$Number_of_mismatches)
    x <- x[do.call(order, c(keys, method = "radix")), ]
    rownames(x) <- NULL
    x
}

# the accessors on the stored inputs give what the plyr-based code of the
# previous version gave
test_that("the accessors agree with the previous results", {
    ref <- reference()
    templates <- ref$inputs$templates
    for (set in c("fw", "rev", "both", "mixed")) {
        primers <- ref$inputs$primers[[set]]
        out <- function(kind) ref$outputs[[paste0(kind, ".syn_", set)]]
        # the column of the coverage model is gone with the model
        reference_mm <- out("mm")
        keep <- !colnames(reference_mm) %in%
            c("coverage_model", "Position_3terminusLocal")
        reference_mm <- reference_mm[, keep]
        # the basic coverage (without the rules) is gone
        constrained <- reference_mm$Coverage_Type == "constrained"
        # a site is one row, where version 1 had one row per mismatch
        worst <- is.na(reference_mm$Position_3prime) |
            reference_mm$Position_3prime == reference_mm$Position_3terminus
        reference_mm <- reference_mm[constrained & worst, ]
        reference_mm$Coverage_Type <- droplevels(reference_mm$Coverage_Type)
        rownames(reference_mm) <- NULL
        sites <- openPrimeR:::prepare_mm_plot(primers, templates)
        sites <- sites[, !colnames(sites) %in% c("Start", "End")]
        by_site <- function(x) {
            x <- x[order(x$Primer, x$Direction, x$Template), ]
            rownames(x) <- NULL
            x
        }
        expect_equal(by_site(sites), by_site(reference_mm))
        # the numbers of primers were counted from the first template of a
        # group only (fixed, tested below)
        expect_equal(counts_dropped(get_cvg_stats(primers, templates)),
            counts_dropped(out("stats")))
        viewed <- get_cvg_stats(primers, templates, for.viewing = TRUE,
            total.percentages = TRUE)
        expect_equal(viewed, out("stats_view"))
        # for sets of both directions only the first row of a template that
        # one direction covers was removed (fixed, tested below)
        if (set %in% c("fw", "rev")) {
            mm2 <- get_cvg_stats(primers, templates, allowed.mismatches = 2)
            expect_equal(counts_dropped(mm2),
                counts_dropped(out("stats_mm2")))
            upd <- openPrimeR:::update_primer_cvg(primers, templates, 3)
            expected <- out("upd")
            expect_equal(as_set(upd$Covered_Seqs),
                as_set(expected$Covered_Seqs))
            upd$Covered_Seqs <- expected$Covered_Seqs <- NULL
            expect_equal(upd, expected)
        }
        template_data <- out("tcd")
        template_data <- template_data[template_data$Status == "constrained", ]
        template_data$Status <- droplevels(template_data$Status)
        rownames(template_data) <- NULL
        cvg_data <- openPrimeR:::get_template_cvg_data(primers, templates)
        expect_equal(by_key(cvg_data), by_key(template_data))
        ratio <- get_cvg_ratio(primers, templates, allowed.mismatches = 2)
        expected <- out("ratio")
        expect_setequal(attr(ratio, "covered_templates"),
            attr(expected, "covered_templates"))
        attr(ratio, "covered_templates") <- NULL
        attr(expected, "covered_templates") <- NULL
        expect_equal(ratio, expected)
        # for pairs the previous code stopped with an error
        if (!is.null(out("stats_primer"))) {
            expect_equal(get_cvg_stats_primer(primers, templates),
                out("stats_primer"))
        }
    }
})

test_that("the accessors agree on published primer sets", {
    ref <- reference()
    list2env(as.list(v1_data("Comparison")), environment())
    primers <- primer.data[[3]]
    templates <- template.data[[3]]
    out <- function(kind) ref$outputs[[paste0(kind, ".Cardona1995")]]
    expect_equal(get_cvg_stats_primer(primers, templates),
        out("stats_primer"))
    expect_equal(counts_dropped(get_cvg_stats(primers, templates)),
        counts_dropped(out("stats")))
    expect_equal(openPrimeR:::update_primer_cvg(primers, templates, 3),
        out("upd"))
    expect_equal(get_cvg_ratio(primers, templates, allowed.mismatches = 2),
        out("ratio"))
    list2env(as.list(v1_data("Ippolito")), environment())
    expect_equal(get_cvg_stats_primer(primer.df, template.df),
        ref$outputs[["ippolito.stats_primer"]])
    expect_equal(counts_dropped(get_cvg_stats(primer.df, template.df)),
        counts_dropped(ref$outputs[["ippolito.stats"]]))
})

test_that("statistics of pairs are available and add up", {
    ref <- reference()
    primers <- ref$inputs$primers$both
    templates <- ref$inputs$templates
    stats <- get_cvg_stats_primer(primers, templates)
    expect_equal(as.character(stats$cvg_per_group$Primer),
        as.character(primers$ID))
    # a primer covers each template of its groups once
    first <- function(x) as.numeric(sub(" .*", "", x))
    per.group <- stats$cvg_per_group[, -1, drop = FALSE]
    covered <- rowSums(apply(per.group, 2, first))
    expect_equal(unname(covered), unname(primers$primer_coverage))
})

# a result that is independent of how fast it is computed: repeating all
# templates n times repeats every count n times
test_that("counts grow with the number of templates", {
    ref <- reference()
    list2env(as.list(v1_data("Ippolito")), environment())
    settings <- settings
    conOptions(settings)$allowed_mismatches <- 4
    templates <- as.data.frame(ref$inputs$templates)
    n <- 6
    many <- templates[rep(seq_len(nrow(templates)), n), ]
    many$ID <- paste0(many$ID, "_", seq_len(nrow(many)))
    many$Identifier <- seq_len(nrow(many))
    many <- Templates(many)
    primers <- ref$inputs$primers$fw
    evaluate <- function(templates) {
        active <- "primer_coverage"
        found <- check_constraints(primers, templates, settings, active)
        found
    }
    once <- suppressWarnings(suppressMessages(evaluate(ref$inputs$templates)))
    again <- suppressWarnings(suppressMessages(evaluate(many)))
    expect_equal(again$primer_coverage, once$primer_coverage * n)
    updated <- openPrimeR:::update_primer_cvg(again, many, 4)
    expect_equal(updated$primer_coverage, again$primer_coverage)
    stats <- get_cvg_stats_primer(again, many)
    base <- get_cvg_stats_primer(once, ref$inputs$templates)
    count <- function(x) as.numeric(sub(" .*", "", unlist(x[, -1])))
    expect_equal(count(stats$cvg_per_group), count(base$cvg_per_group) * n)
    expect_equal(count(stats$cvg_per_nbr_mismatches),
        count(base$cvg_per_nbr_mismatches) * n)
})

test_that("the number of primers of a group counts all of its templates", {
    ref <- reference()
    templates <- ref$inputs$templates
    for (set in c("fw", "rev", "both", "mixed")) {
        primers <- ref$inputs$primers[[set]]
        stats <- get_cvg_stats(primers, templates)
        updated <- openPrimeR:::update_primer_cvg(primers, templates,
            Inf)
        covering <- openPrimeR:::update_template_cvg(templates, updated)
        groups <- stats$Group[stats$Group != "Total"]
        for (group in groups) {
            ids <- covering$Covered_By_Primers[covering$Group == group]
            distinct <- unique(unlist(strsplit(ids, ",")))
            expect_equal(stats$N_primer[stats$Group == group], length(distinct),
                info = paste(set, group))
        }
    }
})

test_that("a template that one direction covers does not count for pairs", {
    ref <- reference()
    templates <- ref$inputs$templates
    for (set in c("both", "mixed")) {
        primers <- ref$inputs$primers[[set]]
        updated <- openPrimeR:::update_primer_cvg(primers, templates, Inf)
        covered <- function(rows) {
            ids <- unlist(strsplit(updated$Covered_Seqs[rows], ","))
            unique(ids[ids != ""])
        }
        fw <- covered(updated$Direction %in% c("fw", "both"))
        rev <- covered(updated$Direction %in% c("rev", "both"))
        every <- covered(rep(TRUE, nrow(updated)))
        expect_setequal(every, intersect(fw, rev))
    }
})

test_that("groups are ordered by byte order, whatever the locale", {
    # an English locale puts "a" before "B", the byte order "B" before "a"
    x <- c("IGHV1-2*01", "IGHV1-18*01", "b", "B", "a")
    byte_order <- sort(x, method = "radix")
    expect_equal(openPrimeR:::group_codes(x), match(x, byte_order))
    expect_equal(openPrimeR:::group_codes(c("b", "B", "a")), c(3L, 1L, 2L))
})
