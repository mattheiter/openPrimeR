context("Check of the templates")

showcase <- function(name) {
    system.file("extdata", "showcase", name, package = "openPrimeR")
}

# a set of templates from sequences, with the leader as window
make_templates <- function(sequences, ids = paste0("t", seq_along(sequences))) {
    names(sequences) <- ids
    path <- tempfile(fileext = ".fasta")
    Biostrings::writeXStringSet(Biostrings::DNAStringSet(sequences), path)
    suppressWarnings(suppressMessages(read_templates(path)))
}

# an open reading frame without stop codons inside, n bases long (a multiple
# of three plus the remainder as extra bases at the end when it is not)
random_gene <- function(n = 240, seed = 1) {
    set.seed(seed)
    bases <- c("A", "C", "G", "T")
    codons <- do.call(paste0, expand.grid(bases, bases, bases))
    codons <- setdiff(codons, c("TAA", "TAG", "TGA"))
    body <- paste(sample(codons, n %/% 3 - 2, TRUE), collapse = "")
    paste0("ATG", body, "TAA", strrep("C", n %% 3))
}

# copies of a gene with one base changed each, never into a stop codon
variants <- function(base, n) {
    stops <- c("TAA", "TAG", "TGA")
    vapply(seq_len(n), function(i) {
        letters <- strsplit(base, "")[[1]]
        at <- 10 + 7 * i
        for (new in setdiff(c("A", "C", "G", "T"), letters[at])) {
            copy <- letters
            copy[at] <- new
            from <- 3 * ((at - 1) %/% 3) + 1
            if (!paste(copy[from:(from + 2)], collapse = "") %in% stops) {
                break
            }
        }
        paste(copy, collapse = "")
    }, character(1))
}

found <- function(table, check, severity = NULL) {
    rows <- table$check == check
    if (!is.null(severity)) {
        rows <- rows & table$severity == severity
    }
    sum(rows)
}

test_that("a clean set raises no finding", {
    templates <- assign_binding_regions(
        make_templates(variants(random_gene(120), 8)))
    expect_equal(nrow(check_templates(templates)), 0)
    expect_output(print(check_templates(templates)), "look fine")
})

test_that("the showcase sets give no error and no warning", {
    for (name in c("Homo_sapiens_TRBV", "Mus_musculus_IGHV")) {
        templates <- suppressWarnings(suppressMessages(
            read_templates(showcase(paste0(name, "_templates.fasta")))))
        regions <- regions_from_annotation(
            showcase(paste0(name, "_regions.gff3")), "signal_peptide")
        windows <- suppressMessages(
            assign_binding_regions(templates, regions = regions))
        table <- check_templates(windows, "fw")
        expect_false(any(table$severity %in% c("error", "warning")),
            info = name)
    }
})

test_that("errors are found where a result would be meaningless", {
    templates <- make_templates(variants(random_gene(), 6))
    templates$ID[2] <- templates$ID[1]
    expect_match(check_templates(templates)$message, "share an ID")
    expect_equal(check_templates(templates)$severity, "error")
    odd <- make_templates(variants(random_gene(), 6))
    odd$Sequence[3] <- "ATGXXXATG"
    expect_equal(found(check_templates(odd), "input", "error"), 1)
    six <- make_templates(variants(random_gene(), 6))
    outside <- assign_binding_regions(six, regions = c(1, 30))
    outside$Allowed_End_fw[2] <- 500L
    expect_equal(found(check_templates(outside), "regions", "error"), 1)
})

test_that("ambiguous bases: a note for few templates, a warning for many", {
    sequences <- variants(random_gene(120), 6)
    substr(sequences[4], 20, 20) <- "N"
    made <- make_templates(sequences)
    templates <- assign_binding_regions(made, regions = c(1, 40))
    table <- check_templates(templates, "fw")
    expect_equal(found(table, "ambiguous", "note"), 1)
    expect_equal(found(table, "ambiguous", "warning"), 0)
    substr(sequences[5], 25, 25) <- "R"
    many <- assign_binding_regions(make_templates(sequences),
        regions = c(1, 40))
    expect_equal(found(check_templates(many, "fw"), "ambiguous", "warning"), 1)
    # outside the region it does not matter
    made <- make_templates(sequences)
    templates <- assign_binding_regions(made, regions = c(1, 15))
    expect_equal(found(check_templates(templates, "fw"), "ambiguous"), 0)
})

test_that("identical sequences and odd lengths are found", {
    base <- random_gene(120)
    sequences <- c(variants(base, 6), base, base)
    templates <- assign_binding_regions(make_templates(sequences))
    expect_equal(found(check_templates(templates), "identical"), 1)
    short <- c(variants(base, 7), substr(base, 1, 40))
    made <- make_templates(short)
    templates <- assign_binding_regions(made, regions = c(1, 30))
    table <- check_templates(templates, "fw")
    expect_equal(found(table, "length", "warning"), 1)
    expect_match(table$message[table$check == "length"], "median length")
})

test_that("partial sequences differ at the ends", {
    base <- random_gene(300, seed = 4)
    complete <- variants(base, 12)
    partial <- vapply(c(40, 90, 130), function(from) {
        substr(complete[1], from, from + 200)
    }, character(1))
    templates <- assign_binding_regions(make_templates(c(complete, partial)),
        regions = c(1, 30))
    table <- check_templates(templates, "fw")
    expect_equal(found(table, "ends", "warning"), 1)
    expect_match(table$message[table$check == "ends"], "3 templates")
    expect_equal(found(check_templates(assign_binding_regions(
        make_templates(complete), regions = c(1, 30)), "fw"), "ends"), 0)
})

test_that("expressed regions need a frame and whole codons", {
    stops <- c("ATGTAATAGTAATAGTAATAGTAGTGATGA", "ATGTAGTAATAGTGATAGTAATAA")
    first <- variants(paste0(stops[1], stops[1]), 3)
    second <- variants(paste0(stops[2], stops[2]), 3)
    templates <- make_templates(c(first, second))
    table <- check_templates(assign_binding_regions(templates))
    expect_gte(found(table, "frame", "warning"), 1)
    coding <- assign_binding_regions(
        make_templates(variants(random_gene(), 6)))
    # a coding sequence that ends in a codon of its own is fine; one that does
    # not is not
    cut <- substr(random_gene(240), 1, 238)
    odd <- assign_binding_regions(make_templates(variants(cut, 6)))
    expect_equal(found(check_templates(coding), "frame", "warning"), 0)
    expect_equal(found(check_templates(odd), "frame", "warning"), 1)
})

test_that("a fragment without a start codon is a note", {
    base <- random_gene(240)
    templates <- assign_binding_regions(make_templates(
        variants(substr(base, 4, 240), 6)))
    table <- check_templates(templates)
    expect_equal(found(table, "frame", "note"), 1)
    expect_false(any(table$severity == "warning"))
})

test_that("design_primers and evaluate_set signal the findings", {
    data(Ippolito, envir = environment())
    templates <- template.df
    warned <- function(expr) {
        tryCatch({
            suppressMessages(expr)
            NULL
        }, openPrimeR_input_warning = function(w) w)
    }
    run <- function(check) {
        evaluate_set(primer.df[1:2, ], templates, settings, check = check)
    }
    condition <- warned(run("warn"))
    expect_s3_class(condition, "openPrimeR_input_warning")
    expect_match(conditionMessage(condition), "check_templates")
    expect_error(suppressWarnings(suppressMessages(run("error"))),
        "points to review")
    expect_null(warned(run("none")))
    old <- options(openPrimeR.check = "none")
    on.exit(options(old))
    expect_null(warned(evaluate_set(primer.df[1:2, ], templates, settings)))
})

test_that("a design keeps the findings in its result", {
    base <- random_gene(150)
    templates <- assign_binding_regions(
        make_templates(c(variants(base, 5), base, base)), regions = c(1, 40),
        expressed.fw = FALSE, expressed.rev = FALSE)
    file <- system.file("extdata", "settings", "A_Taq_PCR_design.xml",
        package = "openPrimeR")
    settings <- suppressMessages(read_settings(file))
    result <- suppressMessages(suppressWarnings(
        design_primers(templates, "fw", settings)))
    expect_s3_class(result$input_checks, "TemplateChecks")
    expect_equal(found(result$input_checks, "identical"), 1)
    none <- suppressMessages(suppressWarnings(
        design_primers(templates, "fw", settings, check = "none")))
    expect_null(none$input_checks)
    strict <- function() {
        design_primers(templates, "fw", settings, check = "error")
    }
    expect_error(suppressMessages(strict()), "points to review")
})

test_that("area 8: no usable region gives the finding, not an error", {
    data(Ippolito, envir = environment())
    templates <- template.df[1:6, ]
    templates$Allowed_Start_fw <- 1000L
    templates$Allowed_End_fw <- 1100L
    found <- check_templates(templates)
    expect_true("regions" %in% found$check)
})
