context("Deprecation notices")

notice <- "is deprecated in openPrimeR 2.0.0"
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
        function() plot_constraint_deviation(primer.df, settings),
        function() plot_cvg_constraints(primer.df, settings),
        function() plot_primer(primer.df[1, ], template.df))
    for (call in calls) {
        expect_length(notices(call()), 1)
    }
})

test_that("the plots that were redesigned are not deprecated", {
    data(Ippolito)
    primers <- evaluated(primer.df, template.df, settings)
    expect_length(notices(plot_primer_subsets(
        list(primers), template.df)), 0)
    expect_length(notices(plot_constraint_fulfillment(primers, settings)), 0)
})

test_that("the notice names the release and the schedule", {
    data(Ippolito)
    done <- evaluated(primer.df, template.df, settings)
    text <- notices(plot_primer(done[1, ], template.df))
    expect_match(text, "deprecated in openPrimeR 2.0.0 and will be defunct",
        fixed = TRUE)
    expect_false(grepl("removed in openPrimeR 2", text, fixed = TRUE))
})

test_that("arguments without an effect give a notice if they are given", {
    data(Ippolito)
    templates <- assign_binding_regions(template.df[1:10, ],
        regions = c(1, 60), expressed.fw = FALSE)
    design <- function(...) {
        suppressMessages(design_primers(
            templates, "fw", settings, max.degen = 1, off.target = FALSE,
            ...))
    }
    expect_length(notices(design()), 0)
    for (argument in list(list(init.algo = "naive"), list(conservation = 1),
        list(cur.results.loc = tempdir()), list(opti.algo = "Greedy"))) {
        expect_length(notices(do.call(design, argument)), 1)
    }
    expect_length(notices(get_initial_primers("x", templates, c(18, 18),
        "fw", conservation = 1)), 1)
    expect_length(notices(get_initial_primers("x", templates, c(18, 18),
        "fw")), 0)
    done <- evaluated(primer.df, template.df, settings)
    expect_length(notices(subset_primer_set(done, template.df,
        cur.results.loc = tempfile())), 1)
})

test_that("deprecated arguments warn", {
    data(Ippolito)
    expect_length(notices(
        read_settings(shipped("A_Taq_PCR_design.xml"), frontend = TRUE)), 1)
    expect_length(notices(assign_binding_regions(template.df[1:2], 
        regions = c(1, 30), primer.length = 20)), 1)
    expect_length(notices(assign_binding_regions(template.df[1:2], 
        regions = c(1, 30))), 0)
    primers <- suppressWarnings(suppressMessages(check_constraints(
        primer.df, assign_binding_regions(template.df, regions = c(1, 150)),
        settings)))
    templates <- assign_binding_regions(template.df, regions = c(1, 150))
    stratified <- function() {
        plot_template_cvg(primers, templates, per.mismatch = TRUE)
    }
    expect_length(notices(stratified()), 1)
    expect_length(notices(plot_template_cvg(primers, templates)), 0)
    # fw and rev as intervals or region files are deprecated
    expect_length(notices(assign_binding_regions(template.df[1:2], 
        c(1, 30), NULL)), 1)
})

test_that("binding regions are not optimized for template structures", {
    data(Ippolito)
    expect_error(assign_binding_regions(template.df[1:2], regions = c(1, 30),
        optimize.region = TRUE), "no longer supported")
    expect_error(suppressWarnings(assign_binding_regions(template.df[1:2],
        regions = c(1, 30), optimize.region = TRUE, primer.length = 20)),
        "no longer supported")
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

test_that("deprecated arguments of the main functions warn once", {
    data(Ippolito)
    primers <- primer.df[1:2, ]
    templates <- template.df[1:3, ]
    templates$Allowed_Start_fw <- 1L
    templates$Allowed_End_fw <- 60L
    templates$Allowed_Start_rev <- 1L
    templates$Allowed_End_rev <- 60L
    # for.shiny of check_constraints
    shiny <- function() {
        check_constraints(primers, templates, settings, "primer_length",
            for.shiny = TRUE)
    }
    expect_length(notices(suppressMessages(shiny())), 1)
    # opti.algo = "ILP" of design_primers is the greedy optimizer
    ilp <- function() {
        design_primers(templates, "fw", settings, opti.algo = "ILP",
            check = "none")
    }
    expect_length(notices(suppressMessages(ilp())), 1)
    # merge.ambig = "merge" of read_primers
    file <- tempfile(fileext = ".fasta")
    writeLines(c(">p1_fw", "ACGTACGTACGTACGTAC", ">p2_fw",
        "ACGTACGTACGTACGTAG"), file)
    merged <- function() read_primers(file, merge.ambig = "merge")
    expect_length(notices(suppressMessages(merged())), 1)
    plain <- function() read_primers(file, merge.ambig = "none")
    expect_length(notices(suppressMessages(plain())), 0)
})

test_that("the progress callback of the Shiny frontend is deprecated", {
    data(Ippolito)
    progress <- function(...) NULL
    primers <- primer.df[1:2, ]
    expect_length(notices(suppressMessages(check_constraints(primers,
        template.df[1:3, ], settings, "primer_length",
        updateProgress = progress))), 1)
    file <- tempfile(fileext = ".fasta")
    writeLines(c(">p1_fw", "ACGTACGTACGTACGTAC"), file)
    expect_length(notices(suppressMessages(read_primers(file,
        updateProgress = progress))), 1)
    expect_length(notices(suppressMessages(read_primers(file))), 0)
})

test_that("PCR entries that no calculation uses are deprecated and not reported", {
    copy <- tempfile(fileext = ".xml")
    file.copy(shipped("A_Taq_PCR_design.xml"), copy)
    found <- notices(read_settings(copy))
    expect_match(found, "use_taq_polymerase")
    expect_match(found, "cycles")
    data(Ippolito, envir = environment())
    table <- openPrimeR:::create_PCR_table(PCR(settings), "report")
    expect_false(any(grepl("Taq|cycles", table[[1]])))
    expect_true(any(grepl("Taq", openPrimeR:::create_PCR_table(PCR(settings),
        "backend")[[1]], ignore.case = TRUE)))
})

test_that("settings written by write_settings read without a notice", {
    data(Ippolito, envir = environment())
    file <- tempfile(fileext = ".xml")
    write_settings(settings, file)
    expect_length(notices(read_settings(file)), 0)
})
