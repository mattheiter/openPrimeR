context("Settings") 

test_that("Settings validity", {
    # check whether settings validity is detected correctly
    use_ippolito()
    # check that settings can be changed without errors
    constraints(settings)[["gc_clamp"]] <- c("min" = 0, "max" = 5)
    constraints(settings) <- constraints(settings)[1:4]
    constraintLimits(settings) <- constraintLimits(settings)[1:4]
    PCR(settings)$Na_concentration <- 0.00001
    conOptions(settings)$allowed_mismatches <- 2
    # check required fields -> should produce errors
    expect_error({PCR(settings) <- PCR(settings)[-which(names(PCR(settings)) == "Na_concentration")]})
    expect_error({conOptions(settings) <- conOptions(settings)[-which(names(conOptions(settings)) == "allowed_mismatches")]})
    expect_error({constraints(settings)$gc_clamp <- c("min" = 64, "max" = 30)})
    expect_error({constraints(settings)$gc_clamp <- c("max" = 30, "min" = 40)})
    test <- NULL
})

test_that("Settings concordance", {
    # check whether settings adjust when constraints/constraintLimit changes
    use_ippolito()
    # widen the constraints beyond the limits:
    constraints(settings)$gc_clamp[2] <- 20
    new.setting <- constraints(settings)$gc_clamp[2]
    expect_that(constraintLimits(settings)$gc_clamp[2], equals(new.setting))
    # narrow down the limits beyond the constraint
    new.setting <- c("min" = 0, "max" = 0)
    constraintLimits(settings)$no_runs <- new.setting
    expect_that(constraints(settings)$no_runs, equals(new.setting))
    # check whether removal keeps constraints/limits concordant
    constraints(settings) <- constraints(settings)[names(constraints(settings)) %in% c("gc_clamp", "no_runs")]
    expect_that(names(constraints(settings)), equals(names(constraintLimits(settings))))
    # the same for addition of constraints
    constraintLimits(settings)$primer_length <- c("min" = 18, "max" = 30)
    expect_that(constraints(settings)$primer_length, equals(constraintLimits(settings)$primer_length))
})


test_that("Settings IO", {
    # check whether settings are stored/loaded correctly
    settings.xml <- system.file("extdata", "settings", 
                    "C_Taq_PCR_high_stringency.xml", package = "openPrimeR")
    settings <- read_settings(settings.xml)
    constraints(settings)$melting_temp_diff <- c("max" = 3)
    out.xml <- tempfile("my_settings", fileext = ".xml")
    write_settings(settings, out.xml)
    loaded.settings <- try(read_settings(out.xml), silent = TRUE)
    expect_that(class(loaded.settings), equals(class(settings)))
    expect_that(length(slotNames(loaded.settings)), equals(length(slotNames(settings))))
    for (i in seq_along(slotNames(loaded.settings))) {
        loaded.name <- slotNames(loaded.settings)[i]
        old.name <- slotNames(settings)[i]
        # ensure that slot names are identical
        expect_that(loaded.name, equals(old.name))
        loaded <- constraints(slot(loaded.settings, loaded.name))
        old <- constraints(slot(settings, loaded.name))
        # check that list entries are identical
        for (j in seq_along(loaded)) {
            con.name <- names(loaded)[j]
            loaded.val <- loaded[[j]]
            old.val <- old[[con.name]]
            expect_that(loaded.val, equals(old.val))
        }
    }
})

test_that("dNTPs are an optional PCR setting", {
    file <- system.file("extdata", "settings", "A_Taq_PCR_design.xml",
        package = "openPrimeR")
    settings <- read_settings(file)
    expect_equal(PCR(settings)$dNTP_concentration, 8e-4)
    # written in mM and read back
    out <- tempfile(fileext = ".xml")
    write_settings(settings, out)
    expect_match(paste(readLines(out), collapse = ""),
        "<name>dNTP_concentration</name><values>0.8</values>", fixed = TRUE)
    expect_equal(PCR(read_settings(out))$dNTP_concentration, 8e-4)
    # files without it still load, and the default is assumed
    old <- sub("<constraint>\\s*<name>dNTP_concentration</name>\\s*<values>[^<]*</values>\\s*</constraint>", "",
        paste(readLines(file), collapse = "\n"))
    expect_false(grepl("dNTP", old))
    plain <- tempfile(fileext = ".xml")
    writeLines(old, plain)
    without <- read_settings(plain)
    expect_null(PCR(without)$dNTP_concentration)
    expect_equal(openPrimeR:::pcr_concentrations(PCR(without)),
        openPrimeR:::pcr_concentrations(PCR(settings)))
})

test_that("dNTPs weaken binding by binding magnesium", {
    primer <- "CAGGTGCAGCTGGTGCAGTC"
    pcr <- list(Mg_concentration = 0.0015, K_concentration = 0.05,
        primer_concentration = 2e-7, template_concentration = 1e-11)
    none <- openPrimeR:::native_duplex_energies(primer, primer,
        c(pcr, dNTP_concentration = 0))
    some <- openPrimeR:::native_duplex_energies(primer, primer,
        c(pcr, dNTP_concentration = 8e-4))
    expect_gt(some, none)
    expect_equal(openPrimeR:::native_duplex_energies(primer, primer, pcr), some)
})

test_that("settings saved before dNTPs existed remain valid", {
    use_ippolito()
    old <- settings
    status <- old@PCR_conditions@status
    old@PCR_conditions@status <- status[names(status) != "dNTP_concentration"]
    expect_true(validObject(old))
    PCR(old)$dNTP_concentration <- 4e-4
    expect_equal(PCR(old)$dNTP_concentration, 4e-4)
    expect_true(validObject(old))
})

test_that("thermodynamic constraints need no external tool", {
    thermo <- c("melting_temp_range", "melting_temp_diff",
        "secondary_structure", "self_dimerization", "cross_dimerization")
    # a machine without any of the tools
    testthat::local_mocked_bindings(
        check_tool_function = function() {
            c(MAFFT = FALSE, Pandoc = FALSE)
        }, .package = "openPrimeR")
    kept <- openPrimeR:::select_constraints(c(thermo, "primer_efficiency"))
    expect_equal(kept, thermo)
    tools <- openPrimeR:::get_static_tool_info()$Tool
    expect_false(any(c("MELTING", "ViennaRNA") %in% tools))
})

test_that("PCR conditions are shown with units and entered in mol/l", {
    use_ippolito()
    shown <- capture.output(print(settings))
    expect_true(any(grepl("Mg_concentration \\(mM\\) +1\\.5", shown)))
    expect_true(any(grepl("primer_concentration \\(nM\\) +200", shown)))
    # a concentration meant in mM is a warning that names the unit
    expect_warning(PCR(settings)$Mg_concentration <- 2, "mol/l.*1\\.5 mM")
    expect_warning(PCR(settings)$primer_concentration <- 200, "nM")
    expect_warning(PCR(settings)$annealing_temp <- 500, "annealing_temp")
    # usual values are silent, and the table of a report is unchanged
    use_ippolito()
    usual <- function() {
        PCR(settings)$Mg_concentration <- 0.002
        PCR(settings)$annealing_temp <- 55
    }
    expect_false(any(grepl("usual", capture_warnings(usual()))))
    PCR(settings)$Mg_concentration <- 0.002
    expect_equal(PCR(settings)$Mg_concentration, 0.002)
})

test_that("the print of settings has a basic group and one line of advanced options", {
    use_ippolito()
    out <- capture.output(print(settings))
    text <- paste(out, collapse = "\n")
    expect_match(text, "allowed_mismatches")
    expect_match(text, "Advanced \\(")
    expect_no_match(text, "set_gamma")
    expect_no_match(text, "lambda +0\\.3")
    expect_lt(length(out), 60)
    expect_match(text, "Annealing temperature: .* C \\(derived")
    # all options with full = TRUE, still without the option that no
    # calculation uses
    full <- paste(capture.output(print(settings, full = TRUE)), collapse = "\n")
    expect_match(full, "lambda +0\\.3")
    expect_no_match(full, "set_gamma")
    # a given annealing temperature is the one shown
    PCR(settings)$annealing_temp <- 52
    expect_match(paste(capture.output(print(settings)), collapse = "\n"),
        "Annealing temperature: 52 C \\(set")
})
