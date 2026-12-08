context("Deprecation notices")

notice <- "is deprecated and will be removed in openPrimeR 2"
shipped <- function(name) {
    system.file("extdata", "settings", name, package = "openPrimeR")
}

# all warnings raised by the code that are deprecation notices
notices <- function(code) {
    found <- character(0)
    withCallingHandlers(code, warning = function(w) {
        if (grepl(notice, conditionMessage(w), fixed = TRUE)) {
            found <<- c(found, conditionMessage(w))
        }
        invokeRestart("muffleWarning")
    })
    found
}

test_that("deprecated functions warn once", {
    data(Ippolito)
    data(Comparison)
    primer.df <- evaluated(primer.df, template.df, settings)
    primer.data <- Map(function(primers, templates) {
        evaluated(primers, templates, settings)
    }, primer.data[1:2], template.data[1:2])
    settings <- read_settings(shipped("C_Taq_PCR_high_stringency.xml"))
    calls <- list(
        function() primer_significance(primer.df),
        function() plot_penalty_vs_set_size(primer.data[1:2], settings),
        function() plot_primer_cvg(primer.df, template.df),
        function() plot_primer_subsets(list(primer.df), template.df),
        function() plot_constraint_fulfillment(primer.df, settings),
        function() plot_constraint_fulfillment(primer.data[1:2], settings,
            plot.p.vals = TRUE),
        function() plot_constraint_deviation(primer.df, settings),
        function() plot_cvg_constraints(primer.df, settings))
    for (call in calls) {
        expect_length(notices(call()), 1)
    }
})

test_that("deprecated arguments warn", {
    data(Ippolito)
    expect_length(notices(
        read_settings(shipped("A_Taq_PCR_design.xml"), frontend = TRUE)), 1)
    expect_length(notices(assign_binding_regions(template.df[1:2], 
        regions = c(1, 30), primer.length = 20)), 1)
    expect_length(notices(assign_binding_regions(template.df[1:2], 
        regions = c(1, 30))), 0)
    # fw and rev as intervals or region files are deprecated
    expect_length(notices(assign_binding_regions(template.df[1:2], 
        c(1, 30), NULL)), 1)
})

test_that("binding regions are not optimized for template structures", {
    data(Ippolito)
    expect_error(assign_binding_regions(template.df[1:2], c(1, 30), NULL,
        optimize.region = TRUE), "no longer supported")
    expect_error(assign_binding_regions(template.df[1:2], c(1, 30), NULL,
        optimize.region = TRUE, primer.length = 20), "no longer supported")
})

test_that("only settings files of the user are reported", {
    for (name in list.files(dirname(shipped("A_Taq_PCR_design.xml")),
            pattern = "xml$")) {
        expect_length(notices(read_settings(shipped(name))), 0)
    }
    copy <- tempfile(fileext = ".xml")
    file.copy(shipped("A_Taq_PCR_design.xml"), copy)
    found <- notices(read_settings(copy))
    expect_length(found, 1)
    expect_match(found, "stop_codon")
})

test_that("calls of the package itself stay silent", {
    expect_silent(openPrimeR:::without_deprecation(
        openPrimeR:::deprecate_v2("'x'", "")))
    expect_warning(openPrimeR:::without_deprecation(warning("other")), "other")
})

test_that("the tutorial is deprecated and starts through learnr", {
    skip_if_not_installed("learnr")
    called <- FALSE
    testthat::local_mocked_bindings(
        run_tutorial = function(...) {
            called <<- TRUE
            invisible(NULL)
        },
        .package = "learnr")
    expect_length(notices(runTutorial()), 1)
    expect_true(called)
})
