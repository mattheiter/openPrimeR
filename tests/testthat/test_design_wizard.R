context("Design wizard")

test_that("the wizard does not prompt when not interactive", {
    expect_message(out <- design_wizard(), "needs an interactive")
    expect_null(out)
})

test_that("the wizard writes files and a script that repeats the run", {
    data(Ippolito)
    sub <- template.df[1:30, ]
    folder <- tempfile("wizard")
    answers <- c("fw", "keep", "no", "3", "1", "", "1", folder, "yes")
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

test_that("nothing is written without a confirmation", {
    data(Ippolito)
    folder <- tempfile("wizard")
    answers <- c("fw", "keep", "yes", "", "", "", "", folder, "no")
    sub <- template.df[1:20, ]
    run <- function() design_wizard(sub, answers = answers, estimate = FALSE)
    out <- suppressMessages(suppressWarnings(run()))
    expect_null(out)
    expect_false(dir.exists(folder))
})

test_that("an interval, a motif and a suggestion define the regions", {
    data(Ippolito)
    sub <- template.df[1:20, ]
    asked <- function(extra) {
        answers <- c("fw", extra, "yes", "", "", "", "", tempfile("w"), "yes")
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
    data(Ippolito)
    # directions, two regions, expressed, mismatches, degeneracy, primers,
    # coverage, the two amplicon lengths, folder, confirmation
    answers <- c("", "keep", "keep", "yes", "", "", "", "", "", "",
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
    data(Ippolito)
    answers <- c("", "keep", "keep", "yes", "", "", "", "", "100", "600",
        tempfile("w"), "yes")
    run <- function() {
        design_wizard(template.df[1:20, ], answers = answers, estimate = FALSE)
    }
    made <- suppressMessages(suppressWarnings(run()))
    expect_equal(conOptions(made$settings)$amplicon_min, 100)
    expect_equal(conOptions(made$settings)$amplicon_max, 600)
    stored <- suppressMessages(read_settings(made$files[["settings"]]))
    expect_equal(design_options(stored)$amplicon, c(100L, 600L))
    # the two lengths have to fit
    answers <- c("", "keep", "keep", "yes", "", "", "", "", "900", "100",
        tempfile("w"), "yes")
    expect_error(suppressMessages(suppressWarnings(run())), "amplicon")
})
