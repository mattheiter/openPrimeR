context("Primers") 

test_that("Primer CSV Input", {
    # tests whether csv input/output of primers works
    data(Ippolito)
    primer.csv <- tempfile("my_primers", fileext = ".xml")
    rownames(primer.df) <- NULL
    write.csv(primer.df, file = primer.csv, row.names = FALSE)
    csv.primers <- read_primers(primer.csv)
    expect_that(csv.primers, equals(primer.df))
    # check for error behavior on loading incorrect primers
    test.df <- data.frame(A = 1:3, B = 6:8)
    write.csv(test.df, file = primer.csv, row.names = FALSE)
    expect_error(read_primers(primer.csv))
})

test_that("Primer Set Significance", {
    # check that significance computations provide reasonable results
    data(Ippolito)
    primer.df <- evaluated(primer.df, template.df, settings)
    primer.location <- system.file("extdata", "IMGT_data", "primers", "IGHV", 
                        "Ippolito2012.fasta", package = "openPrimeR")
    primers <- read_primers(primer.location, "_fw", "_rev")
    expect_warning(primer_significance(primers)) # nothing evaluated -> warning
    expect_warning(primer_significance(primer.df, active.constraints = "primer_coverage"))
    p <- suppressWarnings(primer_significance(primer.df)) # not significant
    expect_gt(as.numeric(p), 5e-2)
})

test_that("Primer fw+rev", {
    # check that primer sets with pairs of primers are analyzed correctly
    data(Ippolito)
    primer.location <- system.file("extdata", "IMGT_data", "primers", "Test", 
                        "test_both.fasta", package = "openPrimeR")
    primers <- read_primers(primer.location, "_fw", "_rev")
    constraint.df <- evaluated(primers[1:2, ], template.df, settings)
    expect_equal(nrow(constraint.df), 2)
})

test_that("a report of an evaluated pair set can be created", {
    skip_unless_integration()
    data(Ippolito)
    primer.location <- system.file("extdata", "IMGT_data", "primers", "Test", 
                        "test_both.fasta", package = "openPrimeR")
    primers <- read_primers(primer.location, "_fw", "_rev")
    constraint.df <- check_constraints(primers[1:2,], template.df, settings)
    temp.file <- tempfile(fileext = ".html")
    expect_error(create_report(constraint.df, template.df, temp.file, settings),
        NA)
})

test_that("area 7: column subsetting, column assignment and validation", {
    data(Ippolito, envir = environment())
    cols <- primer.df["Forward"]
    expect_equal(nrow(cols), nrow(primer.df))
    expect_equal(ncol(cols), 1)
    tcols <- template.df["ID"]
    expect_equal(nrow(tcols), nrow(template.df))
    expect_equal(nrow(primer.df[2:3, ]), 2)
    expect_equal(nrow(template.df[2:3, ]), 2)
    # non-syntactic names can be assigned
    p <- primer.df
    p[["my col"]] <- 1
    p$`other col` <- 2
    expect_true("other col" %in% colnames(p))
    expect_s4_class(p, "Primers")
    # an invalid object is reported, not an error in the check
    bad <- as.data.frame(unclass(primer.df))
    bad$Run[1] <- "other"
    expect_true(is.character(openPrimeR:::validate_primers(bad)))
})

test_that("area 7: the highlighted set is looked up by its name", {
    data(Ippolito, envir = environment())
    checked <- suppressWarnings(suppressMessages(
        check_constraints(primer.df[1:3, ], template.df, settings)))
    p <- list(checked)
    t <- list(template.df)
    expect_no_warning(plot_primer_binding_regions(p, t,
        highlight.set = checked$Run[1]))
})
