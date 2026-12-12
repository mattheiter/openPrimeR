context("Templates") 

test_that("Template CSV Input", {
    # tests whether csv input/output of templates works
    data(Ippolito)
    # test whether correct template files are loaded
    template.files <- system.file("extdata", "IMGT_data", "comparison", "templates", 
                              "IGH_templates.csv", package = "openPrimeR")
    template.data <- read_templates(template.files)
    # test whether we can store personal templates
    template.csv <- tempfile("my_templates", fileext = ".csv")
    write.csv(template.df, file = template.csv, row.names = FALSE)
    # reset rownames for test, would be different due to subsetting otherwise
    rownames(template.df) <- NULL
    template.data <- read_templates(template.csv)
    expect_that(template.data, equals(template.df))
    # removed some tests checking for errors when reading since these make problems with testthat environment ..
})
 

test_that("area 7: a FASTA file with an error is not read as a table", {
    file <- tempfile(fileext = ".fasta")
    writeLines(c(">a", "ACGTXX!!", ">b", "ACGT"), file)
    expect_error(suppressMessages(read_templates(file)), "TemplateFormat|error|Error|Unsupported")
    expect_silent(try(suppressWarnings(read_templates(file)), silent = TRUE))
})

test_that("area 7: limits are compared by name", {
    check <- openPrimeR:::check_limit_value
    expect_equal(unname(check(c(min = 1, max = 5), c(max = 9, min = 0))),
        c(TRUE, TRUE))
    expect_equal(unname(check(c(min = 1, max = 5), c(min = 2, max = 9))),
        c(FALSE, TRUE))
})

test_that("E10-16: gaps, keywords and leaders of historic code", {
    ungap <- openPrimeR:::ungap_sequence
    expect_equal(ungap(c("ac.gt", "a..c"), "."), c("acgt", "ac"))
    interval <- function(seq, start, end) {
        df <- data.frame(InputSequence = seq, stringsAsFactors = FALSE)
        unlist(openPrimeR:::binding_interval_ungapped(df, start, end, "-"))
    }
    expect_equal(interval("-acgtacgtacgt", 1, 4), c(1, 3))
    expect_equal(interval("a-cgtacgtacgt", 2, 5), c(2, 4))
    expect_equal(interval("acgtacgt", 2, 5), c(2, 5))
    data(Ippolito, envir = environment())
    kept <- openPrimeR:::remove_seqs_by_keyword(template.df[1:5, ], "(")
    expect_equal(nrow(kept), 5)
    expect_equal(openPrimeR:::get_analysis_mode(primer.df[0, ]), "both")
    expect_equal(openPrimeR:::get_analysis_mode(primer.df[1:3, ]), "fw")
})
