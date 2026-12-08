context("Binding regions from a table")

showcase <- function(name) {
    system.file("extdata", "showcase", name, package = "openPrimeR")
}

showcase_templates <- function(name) {
    suppressWarnings(suppressMessages(
        read_templates(showcase(paste0(name, "_templates.fasta")))))
}

sets <- c("Homo_sapiens_TRBV", "Mus_musculus_IGHV")

test_that("the GFF3 annotation gives the regions of the leader files", {
    for (name in sets) {
        templates <- showcase_templates(name)
        table <- regions_from_annotation(
            showcase(paste0(name, "_regions.gff3")), "signal_peptide")
        wanted <- c("template", "direction", "start", "end", "expressed")
        expect_named(table, wanted, info = name)
        by_table <- suppressMessages(
            assign_binding_regions(templates, regions = table))
        leaders <- showcase(paste0(name, "_leader.fasta"))
        by_file <- suppressWarnings(suppressMessages(
            assign_binding_regions(templates, leaders, NULL,
                expressed.fw = FALSE)
        ))
        for (column in c("Allowed_Start_fw", "Allowed_End_fw", "Expressed_fw",
                "Allowed_fw")) {
            expect_equal(by_table[[column]], by_file[[column]],
                info = paste(name, column))
        }
    }
})

test_that("a table of your own works like the annotation file", {
    templates <- showcase_templates("Homo_sapiens_TRBV")
    table <- data.frame(template = templates$ID, direction = "fw",
        start = 1, end = 40, stringsAsFactors = FALSE)
    found <- suppressMessages(
        assign_binding_regions(templates, regions = table))
    expect_true(all(found$Allowed_Start_fw == 1L))
    expect_true(all(found$Allowed_End_fw == 40L))
    # the summary says what was set
    expect_message(assign_binding_regions(templates, regions = table),
        "73 of 73 templates got a region")
    # expressed is stated outside the table too
    declared <- assign_binding_regions(templates, regions = table,
        expressed.fw = FALSE)
    expect_false(any(declared$Expressed_fw))
})

test_that("regions of both directions come from one table", {
    templates <- showcase_templates("Homo_sapiens_TRBV")
    size <- templates$Sequence_Length
    table <- rbind(
        data.frame(template = templates$ID, direction = "fw", start = 1,
            end = 30, stringsAsFactors = FALSE),
        data.frame(template = templates$ID, direction = "rev",
            start = size - 29, end = size, stringsAsFactors = FALSE))
    found <- suppressMessages(
        assign_binding_regions(templates, regions = table))
    expect_equal(found$Allowed_Start_rev, as.integer(size - 29))
    expect_equal(found$Allowed_End_rev, as.integer(size))
})

test_that("a table with mistakes is refused and names the templates", {
    templates <- showcase_templates("Homo_sapiens_TRBV")
    good <- data.frame(template = templates$ID[1:3], direction = "fw",
        start = 1, end = 30, stringsAsFactors = FALSE)
    use <- function(table) assign_binding_regions(templates, regions = table)
    unknown <- good
    unknown$template[2] <- "NOT_A_TEMPLATE"
    expect_error(use(unknown), "NOT_A_TEMPLATE")
    backwards <- good
    backwards$start[3] <- 50
    expect_error(use(backwards),
        sub(">", "", templates$ID[3], fixed = TRUE))
    outside <- good
    outside$end[1] <- 1e6
    expect_error(use(outside), "end after the end")
    twice <- rbind(good, good[1, ])
    expect_error(use(twice), "more than one region")
    expect_error(use(good[, c("template", "start", "end")]), "columns")
    expect_error(use(transform(good, direction = "both")), "fw or rev")
    both <- function() {
        assign_binding_regions(templates, c(1, 30), NULL, regions = good)
    }
    expect_error(both(), "not both")
})

test_that("annotation files of other types are read or refused", {
    gff <- tempfile(fileext = ".gff3")
    lines <- c("##gff-version 3",
        "a\tx\tCDS\t5\t90\t.\t+\t.\tParent=gA;Direction=rev",
        "b\tx\tgene\t1\t10\t.\t+\t.\tID=b")
    writeLines(lines, gff)
    cds <- regions_from_annotation(gff, "CDS")
    expect_equal(cds$direction, "rev")
    expect_equal(cds$start, 5L)
    parent <- regions_from_annotation(gff, "CDS", id = "Parent")
    expect_equal(parent$template, "gA")
    expect_error(regions_from_annotation(gff, "sig_peptide"), "No region")
    bed <- tempfile(fileext = ".bed")
    writeLines(c("track name=x", "a\t0\t30", "b\t9\t40"), bed)
    table <- regions_from_annotation(bed)
    # BED counts from 0
    expect_equal(table$start, c(1L, 10L))
    expect_equal(table$end, c(30L, 40L))
    expect_error(regions_from_annotation(tempfile(fileext = ".xyz")),
        "does not exist")
    other <- tempfile(fileext = ".xyz")
    writeLines("a", other)
    expect_error(regions_from_annotation(other), "not supported")
})

test_that("one interval is a table for all templates", {
    templates <- showcase_templates("Homo_sapiens_TRBV")
    size <- templates$Sequence_Length
    assign <- function(...) {
        suppressMessages(assign_binding_regions(templates, ...))
    }
    both <- assign(regions = c(1, 30))
    expect_true(all(both$Allowed_Start_fw == 1L))
    expect_true(all(both$Allowed_End_fw == 30L))
    # a reverse interval counts from the last base, as in version 1
    expect_equal(both$Allowed_End_rev, as.integer(size))
    expect_equal(both$Allowed_Start_rev, as.integer(size - 29))
    # the old arguments give the same regions, with a notice
    old <- suppressWarnings(suppressMessages(
        assign_binding_regions(templates, c(1, 30), c(1, 30))
    ))
    for (column in c("Allowed_Start_fw", "Allowed_End_fw", "Allowed_Start_rev",
            "Allowed_End_rev")) {
        expect_equal(both[[column]], old[[column]], info = column)
    }
    expect_warning(assign_binding_regions(templates, c(1, 30), c(1, 30)),
        "deprecated")
    # one direction only, and cut at a short template
    forward <- assign(regions = list(fw = c(1, 5000)))
    expect_equal(forward$Allowed_End_fw, as.integer(size))
    expect_error(assign_binding_regions(templates, regions = c(5, 1)),
        "start <= end")
    expect_error(assign_binding_regions(templates, regions = list(a = 1:2)),
        "must be a table")
})
