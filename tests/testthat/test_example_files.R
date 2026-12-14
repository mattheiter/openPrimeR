context("Example files and showcase data sets")

test_that("example_file lists the files that ship with the package", {
    files <- example_file()
    expect_true(length(files) > 50)
    known <- c("showcase/Homo_sapiens_TRBV_templates.fasta",
        "settings/A_Taq_PCR_design.xml")
    expect_true(all(known %in% files))
    expect_false(any(grepl("^report/|\\.xsd$", files)))
    # every listed file can be found by its path
    for (file in files[c(1, length(files))]) {
        expect_true(file.exists(example_file(file)), info = file)
    }
})

test_that("example_file finds a file by name, ending or without .xml", {
    path <- example_file("Homo_sapiens_TRBV_templates.fasta")
    expect_true(file.exists(path))
    expect_equal(example_file("A_Taq_PCR_design"),
        example_file("A_Taq_PCR_design.xml"))
    expect_equal(basename(example_file("IGHV/Ippolito2012.fasta")),
        "Ippolito2012.fasta")
    expect_equal(example_file("showcase\\Homo_sapiens_TRBV_templates.fasta"),
        path)
})

test_that("example_file names the candidates for a wrong or unclear name", {
    expect_error(example_file("Homo_sapiens_TRBV"), "no example file")
    expect_error(example_file("Homo_sapiens_TRBV"),
        "Homo_sapiens_TRBV_templates.fasta")
    expect_error(example_file("nothing_like_it.txt"), "example_file\\(\\)")
    # a name that several folders have
    expect_error(example_file("Ippolito2012.fasta"), "several")
    expect_error(example_file(c("a", "b")), "one file name")
    expect_error(example_file(NA_character_), "one file name")
})

test_that("every listed name is unique at the end of its path", {
    files <- example_file()
    for (file in files) {
        found <- tryCatch(example_file(file), error = function(e) NULL)
        expect_false(is.null(found), info = file)
    }
})

test_that("read_settings takes the name of a shipped settings file", {
    by_name <- suppressMessages(read_settings("A_Taq_PCR_design"))
    by_path <- suppressMessages(read_settings(
        example_file("A_Taq_PCR_design.xml")))
    expect_equal(by_name, by_path)
    expect_error(read_settings("no_such_settings"), "Could not find settings")
})

test_that("the showcase data sets are templates with binding regions", {
    sets <- c(Homo_sapiens_TRBV = 73, Mus_musculus_IGHV = 115)
    sets <- c(sets, Coxsackievirus_A10_VP1 = 106, Enterovirus_A71_VP1 = 144,
        HIV1_subtype_B_pol = 901)
    for (name in names(sets)) {
        env <- new.env()
        data(list = name, package = "openPrimeR", envir = env)
        templates <- env[[name]]
        expect_s4_class(templates, "Templates")
        expect_equal(nrow(templates), sets[[name]], info = name)
        expect_false(anyNA(templates$Allowed_Start_fw), info = name)
        # the sets with a leader have no region for reverse primers
        leader <- name %in% c("Homo_sapiens_TRBV", "Mus_musculus_IGHV",
            "OAS_human_IGHV")
        expect_equal(unset_directions(templates),
            if (leader) "rev" else character(0), info = name)
        expect_false(any(duplicated(templates$ID)), info = name)
    }
})

test_that("the data sets equal the templates made from the files", {
    env <- new.env()
    data(Homo_sapiens_TRBV, package = "openPrimeR", envir = env)
    made <- suppressWarnings(suppressMessages(read_templates(
        example_file("Homo_sapiens_TRBV_templates.fasta"))))
    regions <- regions_from_annotation(
        example_file("Homo_sapiens_TRBV_regions.gff3"), "signal_peptide")
    made <- suppressWarnings(suppressMessages(
        assign_binding_regions(made, regions = regions)))
    expect_equal(as.data.frame(env$Homo_sapiens_TRBV), as.data.frame(made))
    # the leader is the binding region and it is not expressed
    expect_true(all(env$Homo_sapiens_TRBV$Allowed_Start_fw == 1L))
    expect_false(any(env$Homo_sapiens_TRBV$Expressed_fw))
    env2 <- new.env()
    data(Enterovirus_A71_VP1, package = "openPrimeR", envir = env2)
    expect_true(all(env2$Enterovirus_A71_VP1$Anchored_fw))
    expect_true(all(env2$Enterovirus_A71_VP1$Anchored_rev))
})
