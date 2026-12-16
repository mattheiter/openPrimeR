context("Design wizard")

test_that("the wizard does not prompt when not interactive", {
    expect_message(out <- design_wizard(), "needs an interactive")
    expect_null(out)
})

test_that("the wizard writes files and a script that repeats the run", {
    use_ippolito()
    sub <- template.df[1:30, ]
    folder <- tempfile("wizard")
    answers <- c("fw", "keep", "no", "3", "1", "", "", "100", "", "", folder, "yes")
    run <- function() design_wizard(sub, answers = answers)
    made <- suppressMessages(suppressWarnings(run()))
    expect_true(all(file.exists(made$files)))
    expect_equal(nrow(made$templates), 30)
    expect_equal(conOptions(made$settings)$allowed_mismatches, 3)
    expect_false(any(made$templates$Expressed_fw))
    # the code of the folder reproduces a design with the same arguments
    env <- new.env()
    script <- made$files[["script"]]
    suppressMessages(suppressWarnings(source(script, local = env)))
    again <- function() {
        design_primers(made$templates, "fw", made$settings, required.cvg = 1,
            max.degen = 1, max.primers = 0)
    }
    direct <- suppressMessages(suppressWarnings(again()))
    expect_equal(as.character(env$result$opti$Forward),
        as.character(direct$opti$Forward))
})

test_that("the script is valid R for paths with backslashes", {
    # a Windows path has `\U`, which R reads as a unicode escape in a string
    files <- list(settings = "C:\\Users\\me\\settings.xml",
        templates = "C:\\Users\\me\\templates.rds")
    code <- openPrimeR:::wizard_script(files, "\"fw\", settings", "today")
    exprs <- parse(text = code)
    expect_equal(eval(exprs[[2]][[3]][[2]]), files$settings)
    expect_equal(eval(exprs[[3]][[3]][[2]]), files$templates)
})

test_that("nothing is written without a confirmation", {
    use_ippolito()
    folder <- tempfile("wizard")
    answers <- c("fw", "keep", "yes", "", "", "", "", "", "", "", folder, "no")
    sub <- template.df[1:20, ]
    run <- function() design_wizard(sub, answers = answers, estimate = FALSE)
    out <- suppressMessages(suppressWarnings(run()))
    expect_null(out)
    expect_false(dir.exists(folder))
})

test_that("an interval, a motif and a suggestion define the regions", {
    use_ippolito()
    sub <- template.df[1:20, ]
    asked <- function(extra) {
        answers <- c("fw", extra, "yes", "", "", "", "", "", "", "", tempfile("w"),
            "yes")
        run <- function() {
            design_wizard(sub, answers = answers, estimate = FALSE)
        }
        suppressMessages(suppressWarnings(run()))
    }
    interval <- asked(c("interval", "5", "40"))
    expect_true(all(interval$templates$Allowed_Start_fw == 5))
    expect_true(all(interval$templates$Allowed_End_fw == 40))
    motif <- asked(c("motif", "CAGGTGCAGCTGGTGGAGTC", "3"))
    expect_equal(nrow(motif$templates), 20)
    suggested <- asked(c("suggest", "1"))
    expect_equal(nrow(suggested$templates), 20)
})

test_that("an empty answer designs both directions", {
    use_ippolito()
    # directions, two regions, expressed, mismatches, degeneracy, primers,
    # coverage, the two amplicon lengths, the two tails, folder, confirmation
    answers <- c("", "keep", "keep", "yes", "", "", "", "", "", "", "", "", "",
        tempfile("w"), "yes")
    run <- function() {
        design_wizard(template.df[1:20, ], answers = answers, estimate = FALSE)
    }
    made <- suppressMessages(suppressWarnings(run()))
    script <- readLines(made$files[["script"]])
    wanted <- "design_primers(templates, \"both\""
    expect_true(any(grepl(wanted, script, fixed = TRUE)))
})

test_that("the wizard asks for the amplicon length and stores it", {
    use_ippolito()
    answers <- c("", "keep", "keep", "yes", "", "", "", "", "", "100", "600",
        "", "", tempfile("w"), "yes")
    run <- function() {
        design_wizard(template.df[1:20, ], answers = answers, estimate = FALSE)
    }
    made <- suppressMessages(suppressWarnings(run()))
    expect_equal(conOptions(made$settings)$amplicon_min, 100)
    expect_equal(conOptions(made$settings)$amplicon_max, 600)
    stored <- suppressMessages(read_settings(made$files[["settings"]]))
    expect_equal(design_options(stored)$amplicon, c(100L, 600L))
    # the two lengths have to fit
    answers <- c("", "keep", "keep", "yes", "", "", "", "", "", "900", "100",
        "", "", tempfile("w"), "yes")
    expect_error(suppressMessages(suppressWarnings(run())), "amplicon")
})

test_that("a template file that does not exist is asked for again", {
    file <- system.file("extdata", "showcase",
        "Homo_sapiens_TRBV_templates.fasta", package = "openPrimeR")
    typed <- c(tempfile("missing"), "", file, "fw", "keep")
    asked <- 0
    testthat::local_mocked_bindings(
        interactive = function() TRUE,
        readline = function(prompt) {
            asked <<- asked + 1
            if (asked > length(typed)) stop("stop here")
            typed[asked]
        },
        .package = "base"
    )
    log <- character()
    out <- try(withCallingHandlers(design_wizard(),
        message = function(m) {
            log <<- c(log, conditionMessage(m))
            invokeRestart("muffleMessage")
        }), silent = TRUE)
    expect_true(any(grepl("There is no such file", log)))
    expect_true(any(grepl("Please enter a file name", log)))
    # the wizard went on after the file: the directions were asked
    expect_gt(asked, 3)
})

test_that("templates without regions are designed as a whole gene", {
    use_ippolito()
    sub <- openPrimeR:::clear_regions(template.df[1:20, ], c("fw", "rev"))
    # the default region (gene) is expressed, so that is not asked
    answers <- c("fw", "", "", "", "", "", "", "", "", tempfile("w"), "yes")
    made <- suppressMessages(suppressWarnings(
        design_wizard(sub, answers = answers, estimate = FALSE)))
    expect_true(all(made$templates$Anchored_fw))
    expect_true(all(made$templates$Expressed_fw))
    expect_equal(openPrimeR:::unset_directions(made$templates), "rev")
})

test_that("the required coverage is asked in percent", {
    use_ippolito()
    sub <- template.df[1:20, ]
    folder <- tempfile("w")
    answers <- c("fw", "keep", "yes", "", "", "", "", "90", "", "", folder, "yes")
    made <- suppressMessages(suppressWarnings(
        design_wizard(sub, answers = answers, estimate = FALSE)))
    expect_match(made$call, "required.cvg = 0.9,", fixed = TRUE)
    answers[8] <- "250"
    answers[11] <- tempfile("w")
    made <- suppressMessages(suppressWarnings(
        design_wizard(sub, answers = answers, estimate = FALSE)))
    expect_match(made$call, "required.cvg = 1,", fixed = TRUE)
})

test_that("the wizard takes the partner primers of a one-direction design", {
    use_ippolito()
    sub <- template.df[1:20, ]
    fasta <- tempfile(fileext = ".fasta")
    writeLines(c(">Cm", "ATGGAGTCGGGAAGGAAGTC"), fasta)
    folder <- tempfile("w")
    answers <- c("fw", "keep", "yes", "", "", "", "", "", fasta, "", "", folder, "yes")
    run <- function(answers) {
        design_wizard(sub, answers = answers, estimate = FALSE)
    }
    made <- suppressMessages(suppressWarnings(run(answers)))
    expect_match(made$call, "partners = partners", fixed = TRUE)
    partners <- readRDS(made$files[["partners"]])
    expect_equal(as.character(partners$ID), "Cm_rev")
    expect_true(all(partners$Partner))
    script <- readLines(made$files[["script"]])
    expect_true(any(grepl("partners <- readRDS(", script, fixed = TRUE)))
    # a mistyped name must not give a design without the partner
    answers[9] <- tempfile("missing")
    expect_error(suppressMessages(suppressWarnings(run(answers))),
        "There is no such file")
    # an empty answer of a user ends the question
    typed <- c("fw", "keep", "yes", "", "", "", "", "", "", "",
        tempfile("w"), "no")
    asked <- 0
    testthat::local_mocked_bindings(
        interactive = function() TRUE,
        readline = function(prompt) {
            asked <<- asked + 1
            if (asked > length(typed)) stop("stop here")
            typed[asked]
        },
        .package = "base"
    )
    out <- suppressMessages(suppressWarnings(
        design_wizard(sub, estimate = FALSE)))
    expect_null(out)
    expect_equal(asked, length(typed))
})

test_that("the wizard asks for the 5' tail and stores it", {
    use_ippolito()
    tail <- "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"
    answers <- c("fw", "keep", "yes", "", "", "", "", "", "", tail, tempfile("w"),
        "yes")
    run <- function(answers) {
        design_wizard(template.df[1:20, ], answers = answers,
            estimate = FALSE)
    }
    made <- suppressMessages(suppressWarnings(run(answers)))
    expect_equal(conOptions(made$settings)$nonbinding_tail_fw, tail)
    stored <- suppressMessages(read_settings(made$files[["settings"]]))
    expect_equal(conOptions(stored)$nonbinding_tail_fw, tail)
    # not a sequence: the wizard says so and keeps no tail
    answers[10] <- "nextera"
    answers[11] <- tempfile("w")
    expect_message(made <- suppressWarnings(run(answers)), "IUPAC")
    expect_null(conOptions(made$settings)$nonbinding_tail_fw)
})
