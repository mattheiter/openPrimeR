# Guided setup and stored configuration (E5-11). Everything is written to a
# temporary directory; nothing prompts.

test_that("a non-interactive session never asks and never stores", {
    withr::local_options(openPrimeR.config_dir = tempfile("config"))
    expect_message(out <- setup_wizard(), "interactive")
    expect_null(out)
    expect_false(dir.exists(config_dir()))
})

test_that("empty answers keep the defaults and need confirmation", {
    withr::local_options(openPrimeR.config_dir = tempfile("config"))
    expect_message(out <- setup_wizard(answers = c(rep("", 14), "no")),
        "Nothing was stored")
    expect_null(out)
    expect_false(dir.exists(config_dir()))
    suppressMessages(path <- setup_wizard(answers = c(rep("", 14), "yes")))
    expect_true(file.exists(path))
    # the same folder, spelled with / by dirname() and with \ by tempfile()
    # on Windows
    expect_identical(normalizePath(dirname(path), winslash = "/"),
        normalizePath(config_dir(), winslash = "/"))
    stored <- read_config()
    shipped <- resolve_settings(NULL)
    expect_identical(PCR(stored$settings), PCR(shipped$settings))
    expect_equal(stored$options$max_degen, 16)
})

test_that("answers are stored and used by resolve_settings", {
    withr::local_options(openPrimeR.config_dir = tempfile("config"))
    # preset questions: Mg, K, Na, Tris, dNTP, primer, mismatches,
    # expressed, max_degen, max_primers, threads
    answers <- c("2.5", rep("", 5), "3", "no", "8", "12", "2", "", "", "", "yes")
    suppressMessages(setup_wizard(answers = answers))
    stored <- read_config()
    expect_equal(PCR(stored$settings)$Mg_concentration, 2.5e-3)
    expect_equal(conOptions(stored$settings)$allowed_mismatches, 3)
    expect_false(stored$options$expressed)
    expect_equal(stored$options$max_degen, 8)
    expect_equal(stored$options$max_primers, 12)
    expect_equal(stored$options$threads, 2)
    used <- resolve_settings(NULL)
    expect_match(used$source, "stored configuration")
    expect_equal(PCR(used$settings)$Mg_concentration, 2.5e-3)
})

test_that("invalid answers keep the default with a message", {
    withr::local_options(openPrimeR.config_dir = tempfile("config"))
    answers <- c("abc", rep("", 13), "no")
    expect_message(setup_wizard(answers = answers), "not valid")
})

test_that("settings supplied by the user take precedence", {
    withr::local_options(openPrimeR.config_dir = tempfile("config"))
    suppressMessages(setup_wizard(answers = c("2.5", rep("", 13), "yes")))
    file <- system.file("extdata", "settings", "B_Taq_PCR_evaluate.xml",
        package = "openPrimeR")
    own <- suppressMessages(read_settings(file))
    expect_match(resolve_settings(own)$source, "supplied")
    expect_match(resolve_settings(file)$source, "settings file")
    expect_error(resolve_settings(42), "DesignSettings")
})

test_that("without stored configuration the shipped settings are used", {
    withr::local_options(openPrimeR.config_dir = tempfile("config"))
    expect_null(read_config())
    used <- resolve_settings(NULL)
    expect_match(used$source, "shipped")
    expect_s4_class(used$settings, "DesignSettings")
    expect_message(expect_null(show_config()), "no stored configuration")
})

test_that("reset_config removes only after confirmation", {
    withr::local_options(openPrimeR.config_dir = tempfile("config"))
    suppressMessages(setup_wizard(answers = c(rep("", 14), "yes")))
    expect_message(expect_false(reset_config(answers = "no")), "Nothing")
    expect_false(is.null(read_config()))
    expect_message(expect_true(reset_config(answers = "yes")), "removed")
    expect_null(read_config())
    expect_message(reset_config(), "no stored")
})

test_that("an invalid typed answer is asked again, not skipped", {
    question <- list(key = "confirm", text = "Save (yes/no)", default = "no",
        type = "choice", choices = c("yes", "no"))
    typed <- c("maybe", "7", "Yes")
    asked <- 0
    testthat::local_mocked_bindings(
        readline = function(prompt) {
            asked <<- asked + 1
            typed[asked]
        },
        .package = "base"
    )
    expect_message(
        reply <- ask_question(question, list(queue = list()), TRUE),
        "Please enter one of: yes, no"
    )
    expect_equal(reply$value, "yes")
    expect_equal(asked, 3)
})

test_that("an invalid scripted answer keeps the default", {
    question <- list(key = "confirm", text = "Save (yes/no)", default = "no",
        type = "choice", choices = c("yes", "no"))
    expect_message(
        reply <- ask_question(question, list(queue = list("maybe")), FALSE),
        "keeping no"
    )
    expect_equal(reply$value, "no")
})

test_that("an empty answer to a required question is asked again", {
    question <- list(key = "confirm", text = "Save (yes/no)", default = "no",
        type = "choice", choices = c("yes", "no"), required = TRUE)
    typed <- c("", "  ", "yes")
    asked <- 0
    testthat::local_mocked_bindings(
        readline = function(prompt) {
            asked <<- asked + 1
            typed[asked]
        },
        .package = "base"
    )
    expect_message(
        reply <- ask_question(question, list(queue = list()), TRUE),
        "Please enter one of: yes, no"
    )
    expect_equal(reply$value, "yes")
    expect_equal(asked, 3)
    # a script with an empty answer still keeps the default
    reply <- ask_question(question, list(queue = list("")), FALSE)
    expect_equal(reply$value, "no")
})

test_that("a long explanation goes before the prompt, which stays short", {
    question <- list(key = "mode", text = "Binding region", default = "keep",
        type = "choice", choices = c("keep", "interval"),
        intro = paste(rep("explanation", 40), collapse = " "))
    prompts <- character()
    testthat::local_mocked_bindings(
        readline = function(prompt) {
            prompts <<- c(prompts, prompt)
            "interval"
        },
        .package = "base"
    )
    expect_message(
        reply <- ask_question(question, list(queue = list()), TRUE),
        "explanation explanation"
    )
    expect_equal(reply$value, "interval")
    expect_lt(nchar(prompts[1]), 256)
})

test_that("the wizard points to design_wizard() after storing", {
    withr::local_options(openPrimeR.config_dir = tempfile("config"))
    expect_message(setup_wizard(answers = c(rep("", 14), "yes")),
        "run design_wizard\\(\\)")
})

test_that("area 8: zero mismatches and a short yes are accepted", {
    withr::local_options(openPrimeR.config_dir = tempfile("config"))
    answers <- c(rep("", 6), "0", rep("", 7), "y")
    suppressMessages(path <- setup_wizard(answers = answers))
    expect_true(file.exists(path))
    expect_equal(conOptions(read_config()$settings)$allowed_mismatches, 0)
})

test_that("area 8: the stored maximal number of primers is used", {
    withr::local_options(openPrimeR.config_dir = tempfile("config"))
    answers <- c(rep("", 8), "", "2", "", "", "", "", "yes")
    suppressMessages(setup_wizard(answers = answers))
    expect_equal(read_config()$options$max_primers, 2)
    data(Ippolito, envir = environment())
    result <- suppressWarnings(suppressMessages(
        design_primers(template.df[1:30, ], "fw")))
    expect_lte(nrow(result$opti), 2)
})

test_that("the wizard asks for an optional annealing temperature (P01-14)", {
    withr::local_options(openPrimeR.config_dir = tempfile("config"))
    # empty: derived from the melting range, nothing stored
    suppressMessages(setup_wizard(answers = c(rep("", 14), "yes")))
    expect_true(is.na(given_annealing(read_config()$settings)))
    # given: stored in the PCR conditions and used by the gate
    suppressMessages(setup_wizard(answers = c(rep("", 13), "58", "yes")))
    stored <- read_config()$settings
    expect_equal(given_annealing(stored), 58)
    expect_equal(gate_temperature(stored), 58)
})

test_that("functions with settings take an object, a file name, a path or nothing", {
    data(Ippolito, envir = environment())
    done <- evaluated(primer.df[1:3, ], template.df, settings)
    old <- options(openPrimeR.config_dir = tempfile("none"))
    on.exit(options(old))
    file <- example_file("C_Taq_PCR_high_stringency.xml")
    forms <- list(object = settings, name = "C_Taq_PCR_high_stringency",
        path = file, nothing = NULL)
    for (form in names(forms)) {
        value <- forms[[form]]
        checked <- suppressWarnings(suppressMessages(
            check_constraints(primer.df[1:3, ], template.df, value,
                active.constraints = "primer_length")))
        expect_s4_class(checked, "Primers")
        filtered <- suppressWarnings(suppressMessages(
            filter_primers(primer.df[1:3, ], template.df, value,
                active.constraints = "primer_length")))
        expect_s4_class(filtered, "Primers")
        scored <- suppressMessages(score_primers(primer.df[1:3, ], value))
        expect_true(is.list(scored) || is.data.frame(scored) || is.numeric(scored))
        evaluation <- suppressWarnings(suppressMessages(
            evaluate_set(primer.df[1:3, ], template.df, value)))
        expect_s3_class(evaluation, "Evaluation")
        tables <- suppressWarnings(suppressMessages(
            result_tables(done, template.df, value)))
        expect_true("templates" %in% names(tables))
        plot <- suppressWarnings(suppressMessages(
            plot_constraint(done, value, active.constraints = "gc_ratio")))
        expect_s3_class(plot, "ggplot")
    }
})

test_that("a message says which settings were used if none were given", {
    data(Ippolito, envir = environment())
    old <- options(openPrimeR.config_dir = tempfile("none"))
    on.exit(options(old))
    expect_message(suppressWarnings(check_constraints(primer.df[1:2, ],
        template.df, active.constraints = "primer_length")),
        "Using the shipped settings")
    expect_silent(suppressWarnings(check_constraints(primer.df[1:2, ],
        template.df, settings, active.constraints = "primer_length")))
    expect_error(check_constraints(primer.df[1:2, ], template.df, 3),
        "DesignSettings")
})
