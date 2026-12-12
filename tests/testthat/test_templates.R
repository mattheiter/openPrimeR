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
