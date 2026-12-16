context("Templates without a binding region")

quiet <- function(x) suppressWarnings(suppressMessages(x))

# 12 templates as they are read, without a region
plain_templates <- function() {
    use_ippolito()
    file <- tempfile(fileext = ".fasta")
    on.exit(unlink(file))
    sub <- template.df[1:12, ]
    writeLines(c(rbind(paste0(">t", 1:12), sub$Sequence)), file)
    read_templates(file)
}

test_that("read_templates() sets no region without a choice", {
    templates <- plain_templates()
    expect_s4_class(templates, "Templates")
    expect_true(validObject(templates))
    expect_equal(unset_directions(templates), c("fw", "rev"))
    expect_true(all(templates$Allowed_fw == "" & templates$Allowed_rev == ""))
    expect_output(print(templates), "Forward binding region: not set")
    # a region that is given is set, the other one is not
    file <- tempfile(fileext = ".fasta")
    writeLines(c(">a", strrep("ACGT", 20)), file)
    one <- read_templates(file, fw.region = c(1, 30))
    expect_equal(c(one$Allowed_Start_fw, one$Allowed_End_fw), c(1, 30))
    expect_equal(unset_directions(one), "rev")
})

test_that("a region sets only the direction that was given", {
    templates <- plain_templates()
    set <- openPrimeR:::without_deprecation(
        assign_binding_regions(templates, fw = c(1, 40)))
    expect_equal(unset_directions(set), "rev")
    set <- assign_binding_regions(templates)
    expect_length(unset_directions(set), 0)
})

test_that("unset regions survive a CSV file, also for one template", {
    templates <- plain_templates()
    for (n in c(12, 1)) {
        file <- tempfile(fileext = ".csv")
        sub <- templates[seq_len(n), ]
        utils::write.csv(as.data.frame(sub), file, row.names = FALSE)
        back <- read_templates(file)
        expect_equal(unset_directions(back), c("fw", "rev"))
        expect_equal(back$Allowed_fw, rep("", n))
        expect_equal(back$Sequence, sub$Sequence)
    }
})

test_that("a design without a region stops and names the choices", {
    use_ippolito()
    templates <- plain_templates()
    expect_error(design_primers(templates, "fw", settings),
        "assign_binding_regions\\(templates\\)")
    expect_error(design_primers(templates, "fw", settings),
        "expressed.fw = FALSE")
    expect_error(get_initial_primers("x", templates, c(18, 18), "fw"),
        "No binding region is set for forward primers")
    forward <- clear_regions(assign_binding_regions(templates), "rev")
    expect_error(design_primers(forward, "both", settings),
        "mode.directionality = \"fw\"", fixed = TRUE)
})

test_that("the direction that is not designed needs no region", {
    use_ippolito()
    both <- assign_binding_regions(plain_templates())
    run <- function(x) {
        quiet(design_primers(x, "fw", settings, max.degen = 1))$opti$Forward
    }
    expect_equal(run(clear_regions(both, "rev")), run(both))
})

test_that("an evaluation takes the whole template and warns once", {
    use_ippolito()
    templates <- plain_templates()
    set <- primer.df[1:3, ]
    found <- capture_warnings(
        checked <- suppressMessages(
            check_constraints(set, templates, settings)))
    expect_equal(sum(grepl("No binding region is set", found)), 1)
    expect_match(found[grepl("No binding", found)], "for forward primers")
    whole <- whole_regions(templates)
    expect_equal(whole$Allowed_fw, templates$Sequence)
    wanted <- quiet(check_constraints(set, whole, settings))
    expect_equal(checked$primer_coverage, wanted$primer_coverage)
    expect_gt(sum(checked$primer_coverage), 0)
    found <- capture_warnings(suppressMessages(
        evaluate_set(set, templates, settings)))
    expect_equal(sum(grepl("No binding region is set", found)), 1)
    # no warning if the direction of the primers has a region
    found <- capture_warnings(suppressMessages(
        check_constraints(set, clear_regions(template.df[1:12, ], "rev"),
            settings)))
    expect_false(any(grepl("No binding region", found)))
    plot <- plot_primer_binding_regions(checked, templates)
    expect_s3_class(plot, "ggplot")
})

test_that("functions that need a region say that there is none", {
    templates <- plain_templates()
    expect_error(suggest_binding_regions(templates, "fw"),
        "No forward binding region is set")
    expect_error(adjust_binding_regions(templates, c(-10, 5), NULL),
        "no forward binding region")
    expect_warning(checked <- validate_binding_regions(templates, "fw"),
        "12 missing")
    expect_true(all(checked$status == "missing"))
    notes <- check_templates(templates, "fw")
    expect_true(any(notes$check == "regions" & notes$severity == "note"))
    expect_false(any(notes$severity == "error"))
})

test_that("simple tables load from CSV files and through the constructors", {
    dir <- tempfile()
    dir.create(dir)
    primer.file <- file.path(dir, "simple_primers.csv")
    simple <- data.frame(ID = c("a_fw", "b_fw"),
        Forward = c("ACGTACGTACGTACGTACGT", "GGGTTTACGATCGATCGATC"))
    write.csv(simple, primer.file, row.names = FALSE)
    template.file <- file.path(dir, "simple_templates.csv")
    seqs <- c("TTGACGTACGTACGTACGTACGTAAAGGGTTTACGATCGATCGATCCCCAAATTT",
        "GGGACGTACGTACGTACGTACGTCCCGGGTTTACGATCGATCGATCTTTAAATT")
    write.csv(data.frame(ID = c("t1", "t2"), Sequence = seqs),
        template.file, row.names = FALSE)
    primers <- expect_silent(read_primers(primer.file))
    templates <- expect_silent(read_templates(template.file))
    expect_s4_class(primers, "Primers")
    expect_s4_class(templates, "Templates")
    expect_equal(primers$Direction, c("fw", "fw"))
    expect_equal(primers$primer_length_fw, c(20, 20))
    expect_equal(primers$Run, c("simple_primers", "simple_primers"))
    expect_equal(templates$Sequence_Length, nchar(seqs))
    expect_true(all(is.na(templates$Allowed_Start_fw)))
    # the constructors take the same tables
    single <- Primers(data.frame(ID = "x", Reverse = "ACGTACGTAC"))
    expect_equal(single$Direction, "rev")
    single <- Templates(data.frame(ID = "x", Sequence = "acgtacgtac"))
    expect_equal(nrow(single), 1)
    # they can be evaluated (the whole template is the region, with a warning)
    use_ippolito()
    result <- suppressWarnings(suppressMessages(
        check_constraints(primers, templates, settings)))
    expect_equal(nrow(result), 2)
    expect_true("Coverage" %in% names(result) || length(result) > 10)
})

test_that("a table without the needed columns names what is missing", {
    expect_error(Primers(data.frame(Name = "x", Seq = "A")),
        "needs the column 'ID'.*'Name', 'Seq'")
    expect_error(Templates(data.frame(ID = "x")),
        "'ID' and 'Sequence'.*'ID'")
    file <- tempfile(fileext = ".csv")
    write.csv(data.frame(Name = "x", Seq = "A"), file, row.names = FALSE)
    expect_error(read_primers(file), "'Name', 'Seq'")
})

test_that("written primers and templates load as before", {
    use_ippolito()
    file <- tempfile(fileext = ".csv")
    write_primers(primer.df, file)
    plain <- function(x) {
        x <- as.data.frame(x)
        rownames(x) <- NULL
        x
    }
    expect_equal(plain(read_primers(file)), plain(primer.df))
    write_templates(template.df, file)
    expect_equal(plain(read_templates(file)), plain(template.df))
})

test_that("common direction tags are recognised and a direction can be given", {
    seq <- c("ACGTACGTACGTACGTACGT", "GGGTTTACGATCGATCGATC",
        "TTTGGGAAACCCTTTGGGAA", "CCCAAATTTGGGCCCAAATT")
    write_fasta <- function(names) {
        file <- tempfile(fileext = ".fasta")
        writeLines(as.vector(rbind(paste0(">", names), seq)), file)
        file
    }
    pairs <- list(c("_F", "_R"), c("_for", "_reverse"), c("_fwd", "_rev"),
        c("_f", "_r"), c("-FW", "-REV"))
    for (tags in pairs) {
        names <- paste0(c("a", "b", "a", "b"), rep(tags, each = 2))
        file <- write_fasta(names)
        primers <- suppressWarnings(read_primers(file))
        expect_equal(sort(primers$Direction), c("both", "both"), info = tags)
        expect_equal(as.character(primers$ID), c("a", "b"), info = tags)
    }
    # tags that are given are taken literally
    file <- write_fasta(c("a_F", "b_F", "a_R", "b_R"))
    expect_error(read_primers(file, "_fw", "_rev"), "Nothing was read")
    expect_s4_class(read_primers(file, "_F", "_R"), "Primers")
    # a file without tags
    file <- write_fasta(c("a", "b", "c", "d"))
    expect_error(read_primers(file), "direction = \"fw\".*'fw.id'")
    primers <- read_primers(file, direction = "rev")
    expect_equal(primers$Direction, rep("rev", 4))
    expect_equal(nrow(read_primers(file, direction = "fw")), 4)
    expect_error(read_primers(file, direction = "both"))
})

test_that("one Templates object serves a list of primer sets", {
    use_comparison()
    sets <- primer.data[1:3]
    templates <- template.data[[1]]
    checked <- suppressWarnings(suppressMessages(lapply(sets, function(set) {
        check_constraints(set, templates, settings)
    })))
    names(checked) <- c("one", "two", "three")
    shared <- share_templates(checked, templates)
    expect_equal(names(shared$templates), names(checked))
    runs <- vapply(shared$templates, function(x) x$Run[1], character(1))
    expect_equal(unname(runs), names(checked))
    expect_false(is.null(attr(shared$primers[[1]], "evaluation")))
    # one template set gives the same table as the repeated templates
    repeated <- lapply(checked, function(set) templates)
    old <- get_comparison_table(repeated, unname(checked))
    new <- get_comparison_table(templates, checked)
    expect_equal(new$Primers, names(checked))
    expect_equal(new[, setdiff(names(new), "Primers")],
        old[, setdiff(names(old), "Primers")], ignore_attr = TRUE)
    # both orders
    expect_equal(get_comparison_table(checked, templates), new)
    expect_equal(get_comparison_table(checked[[1]], templates)$Primers,
        checked[[1]]$Run[1])
    # the plots
    expect_s3_class(plot_cvg_vs_set_size(checked, templates), "ggplot")
    expect_s3_class(plot_primer_binding_regions(checked, templates), "ggplot")
    expect_s3_class(plot_template_cvg(checked, templates), "ggplot")
    # without names the runs label the sets
    unnamed <- unname(checked)
    expect_equal(names(share_templates(unnamed, templates)$primers),
        make.unique(vapply(unnamed, function(x) x$Run[1], character(1)),
            sep = "-"))
})

test_that("a tag inside a name is part of the identifier", {
    file <- tempfile(fileext = ".fasta")
    lines <- c(">IGHV7-1_fw_01", "ACGTACGTACGTACGTACGT",
        ">IGHV7-1_rev_01", "GGGTTTACGATCGATCGATC")
    writeLines(lines, file)
    primers <- read_primers(file)
    # no pairing by the number, and the names stay as they are
    expect_equal(as.character(primers$ID), c("IGHV7-1_fw_01", "IGHV7-1_rev_01"))
    expect_equal(as.character(primers$Direction), c("fw", "rev"))
})

test_that("status messages follow the option and warnings do not", {
    use_ippolito()
    primers <- primer.df[1:3, ]
    tpl <- template.df[1:20, ]
    withr::local_options(openPrimeR.verbose = TRUE)
    expect_message(openPrimeR:::say("a status"), "a status")
    withr::local_options(openPrimeR.verbose = FALSE)
    expect_silent(openPrimeR:::say("a status"))
    # settings messages are silenced too
    expect_no_message(check_constraints(primers, tpl, settings))
})

test_that("evaluate_set checks only the directions of the primers", {
    use_ippolito()
    primers <- primer.df[primer.df$Direction == "fw", ][1:3, ]
    tpl <- clear_regions(template.df[1:20, ], "rev")
    quiet <- function(x) suppressMessages(x)
    warned <- character()
    withCallingHandlers(quiet(evaluate_set(primers, tpl, settings)),
        warning = function(w) {
            warned <<- c(warned, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    expect_false(any(grepl("reverse", warned)))
    # a finding on the reading frame is said once: the evaluation is silent
    # when the template check has reported it
    tpl <- template.df[1:5, ]
    tpl$Coding_Source <- NULL
    withr::local_options(openPrimeR.frames_reported = TRUE)
    expect_no_warning(openPrimeR:::warn_unknown_frames(tpl, "fw"))
})

test_that("summary() of primers and of a design result is short", {
    use_ippolito()
    primers <- primer.df[1:6, ]
    plain <- summary(primers)
    expect_s3_class(plain, "PrimerSummary")
    expect_equal(plain$oligos[["fw"]] + plain$oligos[["rev"]],
        sum(nchar(primers$Forward) > 0) + sum(nchar(primers$Reverse) > 0))
    expect_output(print(plain), "Not evaluated: check_constraints")
    checked <- suppressMessages(suppressWarnings(
        check_constraints(primers, template.df, settings)))
    expect_output(print(summary(checked)), "Coverage:")
    expect_output(print(summary(checked)), "Evaluation of 6 primers")
    result <- suppressMessages(suppressWarnings(
        design_primers(leader_templates(template.df)[1:15, ], "fw", settings)))
    expect_output(summary(result), "Coverage")
})

test_that("errors say what to change", {
    use_ippolito()
    # a constraint with min > max
    changed <- settings
    expect_error(
        {
            cons <- constraints(changed)
            cons$primer_length <- c(min = 30, max = 18)
            constraints(changed) <- cons
        },
        "primer_length \\(min 30, max 18\\)")
    # a file that does not exist
    expect_error(read_templates("no_such_file.fasta"),
        "template file 'no_such_file.fasta' does not exist")
    # duplicate template IDs are reported
    file <- tempfile(fileext = ".fasta")
    writeLines(c(">a", "ACGTACGTAC", ">a", "ACGTACGTAA", ">b", "ACGTACGTTT"),
        file)
    expect_message(templates <- read_templates(file), "1 template IDs occur")
    expect_equal(templates$ID, c("a_1", "a_2", "b"))
    # a report of primers that are not evaluated
    report <- tempfile(fileext = ".html")
    expect_error(
        create_report(primer.df[1:3, ], template.df[1:5, ], report, settings),
        "not evaluated.*check_constraints")
})
