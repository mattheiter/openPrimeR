# Settings files of version 1 and the shipped files (ticket E5-08).

context("Settings files of version 1")

v1_file <- function(name) {
    testthat::test_path("reference", "v1_settings", paste0(name, ".xml"))
}
names_of_files <- c("A_Taq_PCR_design", "B_Taq_PCR_evaluate",
    "C_Taq_PCR_high_stringency")

test_that("every shipped settings file loads without notes", {
    folder <- system.file("extdata", "settings", package = "openPrimeR")
    shipped <- list.files(folder, pattern = "\\.xml$", full.names = TRUE)
    expect_equal(length(shipped), 3)
    for (file in shipped) {
        expect_silent(suppressMessages(settings <- read_settings(file)))
        expect_message(read_settings(file), "Reading settings file")
        notes <- openPrimeR:::note_changed_settings(file, list())
        expect_length(notes, 0)
        expect_s4_class(settings, "DesignSettings")
    }
})

test_that("files of version 1 load and say what means something else now", {
    for (name in names_of_files) {
        file <- v1_file(name)
        expect_true(file.exists(file))
        messages <- character(0)
        settings <- withCallingHandlers(
            suppressWarnings(read_settings(file)),
            message = function(m) {
                messages <<- c(messages, conditionMessage(m))
                invokeRestart("muffleMessage")
            })
        expect_s4_class(settings, "DesignSettings")
        text <- paste(messages, collapse = "\n")
        # free energies are at 37 degrees Celsius
        expect_match(text, "at 37 degrees Celsius")
        expect_match(text, "self_dimerization")
        expect_match(text, "Melting temperatures")
        expect_match(text, "no longer relaxed")
        expect_match(text, "amino_acid_rule")
    }
})

test_that("removed settings are reported, not silently ignored", {
    file <- v1_file("A_Taq_PCR_design")
    warned <- tryCatch(suppressMessages(read_settings(file)),
        warning = function(w) conditionMessage(w))
    expect_match(warned, "deprecated")
    expect_match(warned, "stop_codon")
})

test_that("entries that no longer exist are left out and named", {
    file <- v1_file("A_Taq_PCR_design")
    messages <- character(0)
    settings <- withCallingHandlers(suppressWarnings(read_settings(file)),
        message = function(m) {
            messages <<- c(messages, conditionMessage(m))
            invokeRestart("muffleMessage")
        })
    text <- paste(messages, collapse = "\n")
    for (name in c("primer_specificity", "coverage_model",
            "allowed_other_binding_ratio")) {
        expect_match(text, name)
    }
    expect_false("primer_specificity" %in% names(constraints(settings)))
    limits <- names(constraintLimits(settings))
    expect_false("primer_specificity" %in% limits)
    expect_false("coverage_model" %in% names(cvg_constraints(settings)))
    options <- names(conOptions(settings))
    expect_false("allowed_other_binding_ratio" %in% options)
    expect_true("allowed_mismatches" %in% names(conOptions(settings)))
})

test_that("the removed models and their data are gone", {
    ns <- asNamespace("openPrimeR")
    for (name in c("CVG_MODEL", "FPR_TABLE", "cvg.ref.dists",
            "predict_coverage", "compute.primer.efficiencies")) {
        expect_false(exists(name, envir = ns, inherits = FALSE), info = name)
    }
})

test_that("the shipped settings contain none of the removed entries", {
    folder <- system.file("extdata", "settings", package = "openPrimeR")
    for (file in list.files(folder, pattern = "xml$", full.names = TRUE)) {
        text <- paste(readLines(file), collapse = "\n")
        for (name in openPrimeR:::removed.settings) {
            expect_false(grepl(name, text, fixed = TRUE), info = file)
        }
    }
})

test_that("settings objects saved with version 1 still work", {
    data(Ippolito, envir = environment())
    # the object of version 1 carries entries that were removed
    old <- settings
    old@constraint_settings@settings$allowed_other_binding_ratio <- 1
    old@constraint_settings@status[["allowed_other_binding_ratio"]] <- TRUE
    expect_true(validObject(old))
    expect_false("primer_specificity" %in% names(constraints(old)))
})

test_that("a file that names the amino acid rule is not told about it", {
    notes <- openPrimeR:::note_changed_settings(v1_file("A_Taq_PCR_design"),
        list(constraint_settings = list(amino_acid_rule = 0)))
    expect_false(any(grepl("amino_acid_rule", notes)))
})
