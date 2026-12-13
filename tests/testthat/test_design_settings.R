context("Design values as settings")

shipped <- function(name) {
    system.file("extdata", "settings", name, package = "openPrimeR")
}

# the gate follows the melting temperature range of the settings, so it is
# compared by itself
without_gate <- function(options) {
    options[setdiff(names(options),
        c("gate", "gate.temperature", "gate.per.variant"))]
}

defaults <- function() openPrimeR:::design_options()

# coverage only, without warnings
coverage_of <- function(primers, templates, settings, ...) {
    only <- "primer_coverage"
    run <- function() {
        check_constraints(primers, templates, settings, only, ...)
    }
    suppressWarnings(run())
}

test_that("the shipped settings carry every design value", {
    for (name in list.files(dirname(shipped("A_Taq_PCR_design.xml")),
            pattern = "xml$")) {
        settings <- suppressMessages(read_settings(shipped(name)))
        options <- openPrimeR:::design_options(settings)
        expect_equal(without_gate(options), without_gate(defaults()),
            info = name)
        given <- names(conOptions(settings))
        mapped <- openPrimeR:::design_setting_names
        keys <- c(unname(mapped), openPrimeR:::design_setting_extra)
        for (key in keys) {
            expect_true(key %in% given, info = paste(name, key))
        }
        # the cutoff of version 1 is no setting any more
        expect_false("annealing_DeltaG" %in% names(cvg_constraints(settings)),
            info = name)
    }
})

test_that("design values are read, written and read again", {
    settings <- suppressMessages(read_settings(shipped("A_Taq_PCR_design.xml")))
    conOptions(settings)$amplicon_min <- 120
    conOptions(settings)$amplicon_max <- 800
    conOptions(settings)$lambda <- 0.5
    conOptions(settings)$local_iterations <- 7
    conOptions(settings)$seed <- 42
    conOptions(settings)$off_target_cutoff <- -10
    conOptions(settings)$min_bound <- 0.8
    file <- tempfile(fileext = ".xml")
    write_settings(settings, file)
    again <- suppressMessages(read_settings(file))
    options <- openPrimeR:::design_options(again)
    expect_equal(options$amplicon, c(120L, 800L))
    expect_equal(options$lambda, 0.5)
    expect_identical(options$local.iterations, 7L)
    expect_identical(options$seed, 42L)
    expect_equal(options$off.target, -10)
    expect_equal(options$gate, openPrimeR:::annealing_gate(51, 2e-7, 0.8))
    # a larger share bound is a lower (stricter) cutoff
    expect_lt(options$gate, defaults()$gate)
    # what was not changed stays
    expect_equal(options$beta, defaults()$beta)
    expect_equal(options$kappa, defaults()$kappa)
})

test_that("old settings without the values take the defaults", {
    data(Ippolito, envir = environment())
    expect_equal(without_gate(openPrimeR:::design_options(settings)),
        without_gate(defaults()))
    old <- file.path("reference", "v1_settings", "A_Taq_PCR_design.xml")
    from_v1 <- suppressWarnings(suppressMessages(read_settings(old)))
    expect_equal(without_gate(openPrimeR:::design_options(from_v1)),
        without_gate(defaults()))
    expect_equal(openPrimeR:::gate_cutoff(from_v1),
        openPrimeR:::design_options(from_v1)$gate)
})

test_that("values that do not fit are refused", {
    settings <- suppressMessages(read_settings(shipped("A_Taq_PCR_design.xml")))
    conOptions(settings)$amplicon_min <- 6000
    expect_error(openPrimeR:::design_options(settings), "amplicon")
    settings <- suppressMessages(read_settings(shipped("A_Taq_PCR_design.xml")))
    conOptions(settings)$cross_dimer_outer_cutoff <- -5
    expect_error(openPrimeR:::design_options(settings), "outer")
})

test_that("design and evaluation use the gate of the settings", {
    data(Ippolito, envir = environment())
    primers <- primer.df[1:2, ]
    templates <- template.df
    templates$Allowed_Start_fw <- 1L
    templates$Allowed_End_fw <- templates$Sequence_Length
    templates$Allowed_Start_rev <- 1L
    templates$Allowed_End_rev <- templates$Sequence_Length
    conOptions(settings)$allowed_mismatches <- 3
    covered <- function(bound) {
        conOptions(settings)$min_bound <- bound
        expect_equal(openPrimeR:::design_options(settings)$gate,
            openPrimeR:::gate_cutoff(settings))
        evaluated <- coverage_of(primers, templates, settings)
        sum(evaluated$primer_coverage)
    }
    open <- covered(0)
    expect_gt(open, 0)
    # a share bound that no binding event reaches leaves no coverage
    expect_equal(covered(0.999999), 0)
    # the default (half bound) is not stricter than none
    default <- covered(0.5)
    expect_lte(default, open)
})

test_that("the annealing temperature of the gate follows the settings", {
    settings <- suppressMessages(read_settings(shipped("A_Taq_PCR_design.xml")))
    # 5 degrees Celsius below the lower end of the melting temperature range
    expect_equal(openPrimeR:::gate_temperature(settings), 51)
    constraints(settings)$melting_temp_range <- c(min = 60, max = 70)
    expect_equal(openPrimeR:::gate_temperature(settings), 55)
    # a given annealing temperature decides
    PCR(settings)$annealing_temp <- 58
    expect_equal(openPrimeR:::gate_temperature(settings), 58)
    # half is bound where the free energy equals RT ln(c / 4)
    expect_equal(openPrimeR:::gate_cutoff(settings),
        0.0019872 * (58 + 273.15) * log(2e-7 / 4))
    # a warmer annealing temperature needs a stronger site
    warm <- openPrimeR:::gate_cutoff(settings)
    PCR(settings)$annealing_temp <- 50
    expect_lt(warm, openPrimeR:::gate_cutoff(settings))
})

test_that("check_constraints returns the score of a given set", {
    data(Ippolito, envir = environment())
    primers <- primer.df[1:3, ]
    templates <- template.df
    templates$Allowed_Start_fw <- 1L
    templates$Allowed_End_fw <- templates$Sequence_Length
    templates$Allowed_Start_rev <- 1L
    templates$Allowed_End_rev <- templates$Sequence_Length
    conOptions(settings)$allowed_mismatches <- 3
    plain <- coverage_of(primers, templates, settings)
    expect_null(attr(plain, "score"))
    scored <- coverage_of(primers, templates, settings, score = TRUE)
    result <- attr(scored, "score")
    wanted <- c("score", "components", "lost", "penalty", "primer_penalties",
        "extra")
    expect_named(result, wanted, ignore.order = TRUE)
    expect_gte(result$score, 0)
    expect_lte(result$score, 100)
    expect_false("size" %in% names(result$components))
    # the points lost and the score add up
    expect_equal(sum(result$lost) + result$score, 100)
    # a better covering set does not score less on coverage
    one <- coverage_of(primers[1, ], templates, settings, score = TRUE)
    expect_lte(attr(one, "score")$components[["coverage"]],
        result$components[["coverage"]])
})

test_that("exact_binding_energy sets the longest loop of a structure", {
    settings <- suppressMessages(read_settings(shipped("A_Taq_PCR_design.xml")))
    options <- openPrimeR:::design_options(settings)
    expect_true(options$exact)
    expect_equal(options$gate.max.loop, 30L)
    for (value in list(FALSE, "FALSE", "false", 0)) {
        conOptions(settings)$exact_binding_energy <- value
        options <- openPrimeR:::design_options(settings)
        expect_false(options$exact)
        expect_equal(options$gate.max.loop, 10L)
    }
    for (value in list(TRUE, "TRUE", 1)) {
        conOptions(settings)$exact_binding_energy <- value
        expect_equal(openPrimeR:::design_options(settings)$gate.max.loop, 30L)
    }
    # written, read again
    conOptions(settings)$exact_binding_energy <- FALSE
    file <- tempfile(fileext = ".xml")
    write_settings(settings, file)
    again <- suppressMessages(read_settings(file))
    expect_false(openPrimeR:::design_options(again)$exact)
    expect_error(conOptions(settings)$exact_binding_energy <- "maybe",
        "invalid class")
    expect_error(openPrimeR:::as_flag("maybe"), "exact_binding_energy")
    options <- openPrimeR:::design_options()
    options$loop.approximate <- 1L
    expect_error(openPrimeR:::check_design_options(options),
        "loop.approximate")
})

test_that("a shorter loop limit reaches the binding sites of the gate", {
    primer <- "GCCGCGGCGCGCGCCGCGGCGCCG"
    template <- paste0("TTTTTTTT", primer, "TTTTTTTT")
    settings <- read_settings(shipped("A_Taq_PCR_design.xml"))
    sites <- function(loop) {
        core_binding_sites(primer, template, 1L, nchar(template), "fw", 0,
            gate = list(cutoff = -9, concentrations = pcr_concentrations(
                PCR(settings)), max_loop = loop))$sites
    }
    # the primer binds its own sequence, with or without long loops
    expect_equal(nrow(sites(30L)), 1L)
    expect_equal(nrow(sites(8L)), 1L)
    expect_error(sites(1L), "longest loop")
})

test_that("a given annealing temperature limits the melting windows (P01-14)", {
    data(Ippolito, envir = environment())
    windows <- data.frame(from = 55:65, to = 55:65 + 5)
    # without one all windows are explored
    expect_equal(nrow(annealing_windows(windows, settings)), 11)
    PCR(settings)$annealing_temp <- 56
    # the lowest primer melts 5 C above: the window from 61
    one <- suppressMessages(annealing_windows(windows, settings))
    expect_equal(one$from, 61)
    # candidates that start above: the lowest window, with a message
    high <- data.frame(from = 63:65, to = 68:70)
    expect_message(two <- annealing_windows(high, settings), "start at 63")
    expect_equal(two$from, 63)
    # no window reaches Ta + 5: stop, naming the temperatures
    PCR(settings)$annealing_temp <- 70
    expect_error(annealing_windows(windows, settings), "70 C.*75 C or higher.*70 C at most")
})
