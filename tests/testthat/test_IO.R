context("Input/Output")

test_that("Settings IO Consistency", {
    # load settings
    filename <- system.file("extdata", "settings", 
                  "C_Taq_PCR_high_stringency.xml", package = "openPrimeR")
    settings <- read_settings(filename)
    settings.file <- tempfile("test_settings", fileext = ".xml")
    write_settings(settings, settings.file)
    # verify that test_settings agree with settings:
    test.settings <- read_settings(settings.file)
    for (i in seq_along(settings)) {
        slot.name <- slotNames(settings)[i]
        setting.slots <- slot(settings, slot.name)
        test.slots <- slot(test.settings, slot.name)
        expect_that(length(setting.slots), equals(length(test.slots)))
        expect_that(names(setting.slots), equals(names(test.slots)))
        expect_that(setting.slots, equals(test.slots))
    }
}) 
 

context("Export")

fasta_labels <- function(file) {
    lines <- readLines(file)
    sub("^>", "", lines[startsWith(lines, ">")])
}

test_that("IUPAC codes are expanded without DECIPHER", {
    expect_equal(openPrimeR:::expand_iupac("acg"), "acg")
    expect_setequal(openPrimeR:::expand_iupac("ar"), c("aa", "ag"))
    expect_length(openPrimeR:::expand_iupac("nnn"), 64)
    expect_error(openPrimeR:::expand_iupac("ax"), "IUPAC")
    expect_error(openPrimeR:::expand_iupac(strrep("n", 8)), "variants")
    same <- Biostrings::DNAStringSet("ayg")
    expect_setequal(openPrimeR:::expand_iupac("ayg"),
        unlist(openPrimeR:::convert_from_iupac("ayg")))
})

test_that("primers are written with their codes or as variants", {
    input <- tempfile(fileext = ".fasta")
    writeLines(c(">a_fw", "acgtr", ">b_fw", "ccggaa"), input)
    primers <- read_primers(input, "_fw")
    file <- tempfile(fileext = ".fasta")
    write_primers(primers, file)
    expect_equal(readLines(file), c(">a_fw", "acgtr", ">b_fw", "ccggaa"))
    write_primers(primers, file, variants = TRUE)
    expect_equal(readLines(file), c(">a_fw_1", "acgta", ">a_fw_2", "acgtg",
        ">b_fw", "ccggaa"))
    # the file reads back as the variants
    expect_equal(nrow(read_primers(file, "_fw")), 3)
    # csv keeps the rows
    csv <- tempfile(fileext = ".csv")
    write_primers(primers, csv, "CSV")
    expect_equal(nrow(read.csv(csv)), 2)
})

test_that("forward and reverse primers of a pair get distinct labels", {
    input <- tempfile(fileext = ".fasta")
    writeLines(c(">p_fw", "acgtacgtac", ">p_rev", "ggccttaagg"), input)
    primers <- read_primers(input, "_fw", "_rev")
    file <- tempfile(fileext = ".fasta")
    write_primers(primers, file)
    expect_equal(fasta_labels(file), c("p_fw", "p_rev"))
    expect_equal(nrow(read_primers(file, "_fw", "_rev")), nrow(primers))
})

test_that("templates are written as FASTA in lines of 60", {
    use_ippolito()
    file <- tempfile(fileext = ".fasta")
    write_templates(template.df[1:3, ], file)
    lines <- readLines(file)
    expect_equal(sum(startsWith(lines, ">")), 3)
    expect_true(all(nchar(lines[!startsWith(lines, ">")]) <= 60))
    back <- Biostrings::readDNAStringSet(file)
    expect_equal(as.character(back[[1]]), toupper(template.df$Sequence[1]))
})

test_that("a spreadsheet is written for a run with a long name", {
    skip_if_not_installed("openxlsx")
    use_ippolito()
    primers <- evaluated(primer.df, template.df, settings)
    primers$Run <- "A_very_long_run_name_that_has_more_than_31_characters"
    file <- tempfile(fileext = ".xlsx")
    covered <- unique(unlist(strsplit(
        with_sites(primers)$Covered_Seqs[3], ",")))
    sub <- template.df[match(covered, template.df$Identifier), ]
    suppressWarnings(create_coverage_xls(primers[3, ], sub, file, settings))
    expect_true(file.exists(file))
})

test_that("missing tools are named", {
    use_ippolito()
    primers <- evaluated(primer.df, template.df, settings)
    local_mocked_bindings(check_report_deps = function() {
        c(Pandoc = FALSE, rmarkdown = TRUE, knitr = TRUE)
    }, .package = "openPrimeR")
    file <- tempfile(fileext = ".html")
    expect_warning(create_report(primers, template.df, file, settings),
        "Pandoc")
    expect_false(file.exists(file))
})

test_that("reports are created for one set and for several", {
    skip_unless_integration()
    skip_if_not(all(openPrimeR:::check_report_deps()), "Pandoc, rmarkdown or knitr missing")
    use_comparison()
    sets <- Map(evaluated, primer.data[1:2], template.data[1:2],
        MoreArgs = list(settings = settings))
    # a folder of its own, not the folder where the report is built
    folder <- tempfile("report")
    file <- file.path(folder, "report.html")
    expect_no_warning(create_report(sets[[1]], template.data[[1]], file,
        settings))
    expect_true(file.exists(file))
    file <- tempfile(fileext = ".html")
    expect_no_warning(create_report(sets, template.data[1:2], file, settings))
    expect_true(file.exists(file))
})

test_that("the primer table of the report is built", {
    use_comparison()
    primers <- evaluated(primer.data[[1]], template.data[[1]], settings)
    tab <- openPrimeR:::view_primers_report(primers, template.data[[1]])
    expect_s3_class(tab, "data.frame")
    expect_gt(nrow(tab), 0)
    expect_true(any(grepl("Amplification", colnames(tab))))
})

test_that("the spreadsheet counts reverse primers by their own mismatches", {
    primers <- data.frame(Direction = c("fw", "rev", "both"),
        Nbr_of_mismatches_fw = c("0,2,0", "0,0,0", "0,2,0"),
        Nbr_of_mismatches_rev = c("0,0,0", "3,0,1", "3,0,0"),
        stringsAsFactors = FALSE)
    found <- allowed_mismatch_index(primers, 1)
    expect_equal(found[[1]], c(1L, 3L))
    # version 1 used the forward mismatches here
    expect_equal(found[[2]], c(2L, 3L))
    expect_equal(found[[3]], 3L)
    expect_equal(allowed_mismatch_index(primers, 3)[[2]], 1:3)
})

test_that("the report table marks ambiguous bases as HTML", {
    marked <- openPrimeR:::format_seqs_html(c("acgtkr", "ACGT"))
    expect_equal(marked[1], "acgt<i>k</i><i>r</i>")
    expect_equal(marked[2], "ACGT")
    escaped <- openPrimeR:::html_escape(c("a<b", "5 & 6", "x>y"))
    expect_equal(escaped, c("a&lt;b", "5 &amp; 6", "x&gt;y"))
    use_ippolito()
    sub <- template.df[1:30, ]
    primers <- evaluated(primer.df[1:3, ], sub, settings)
    tab <- openPrimeR:::view_primers_report(primers, sub)
    expect_true(any(grepl("<i>", tab$Sequence, fixed = TRUE)))
    expect_false(any(grepl("\\", tab$Sequence, fixed = TRUE)))
    html <- openPrimeR:::report_table(tab, "A caption.", escape = FALSE)
    expect_true(grepl("<i>", html, fixed = TRUE))
    expect_false(grepl("&lt;i&gt;", html, fixed = TRUE))
    expect_true(grepl("A caption.", html, fixed = TRUE))
    # cells that are not HTML are escaped
    plain <- openPrimeR:::report_table(data.frame(a = "x<y"), NULL)
    expect_true(grepl("x&lt;y", plain, fixed = TRUE))
})

test_that("a report file name is an HTML name", {
    expect_message(fixed <- openPrimeR:::report_file_name("a/b.pdf"), "HTML")
    expect_equal(fixed, "a/b.html")
    expect_equal(openPrimeR:::report_file_name("r.html"), "r.html")
    expect_message(added <- openPrimeR:::report_file_name("r"), "html")
    expect_equal(added, "r.html")
})

test_that("the facts of a report are counted", {
    use_ippolito()
    primers <- evaluated(primer.df, template.df, settings)
    facts <- openPrimeR:::report_facts(primers, template.df)
    expect_equal(facts$primers, nrow(primer.df))
    expect_equal(facts$templates, nrow(template.df))
    expect_equal(facts$groups, 7)
    expect_match(openPrimeR:::report_facts_html(facts), "templates amplified")
})

test_that("the report is created without LaTeX", {
    skip_if_not(all(openPrimeR:::check_report_deps()), "Pandoc missing")
    use_ippolito()
    primers <- evaluated(primer.df[1:3, ], template.df[1:30, ], settings)
    file <- file.path(tempfile("out"), "r.pdf")
    expect_message(
        suppressWarnings(create_report(primers, template.df[1:30, ], file,
            settings)), "HTML")
    html <- sub("\\.pdf$", ".html", file)
    expect_true(file.exists(html))
    text <- paste(readLines(html, warn = FALSE), collapse = "\n")
    expect_false(grepl("textit|\\\\begin", text))
    expect_true(grepl("<i>", text, fixed = TRUE))
})

test_that("a FASTA file with an empty sequence is refused, by name", {
    file <- tempfile(fileext = ".fasta")
    writeLines(c(">a", "ACGTACGT", ">b", ">c", "ACGTACGT"), file)
    expect_error(read_templates(file), "empty: b")
})

test_that("plain FASTA headers become identifiers without the '>'", {
    file <- tempfile(fileext = ".fasta")
    writeLines(c(">A1", "ACGTACGTAC", ">B2 note", "ACGTACGTAG"), file)
    ids <- as.data.frame(suppressWarnings(read_templates(file)))$ID
    expect_equal(ids, c("A1", "B2 note"))
})

test_that("the format of a file follows from its name", {
    use_ippolito()
    csv <- tempfile(fileext = ".CSV")
    fasta <- tempfile(fileext = ".fasta")
    write_primers(primer.df, csv)
    back <- read_primers(csv)
    expect_equal(as.character(back$ID), as.character(primer.df$ID))
    expect_equal(back$Forward, primer.df$Forward)
    write_primers(primer.df, fasta)
    back <- read_primers(fasta, "_fw", "_rev")
    expect_equal(as.character(back$ID), as.character(primer.df$ID))
    expect_equal(back$Forward, primer.df$Forward)
    write_templates(template.df[1:5, ], csv)
    back <- read_templates(csv)
    expect_equal(back$ID, template.df$ID[1:5])
    expect_equal(back$Allowed_End_fw, template.df$Allowed_End_fw[1:5])
    write_templates(template.df[1:5, ], fasta)
    back <- read_templates(fasta)
    expect_equal(back$ID, template.df$ID[1:5])
    expect_equal(back$Sequence, template.df$Sequence[1:5])
    # a format that is given wins, in any letter case
    write_primers(primer.df, csv, "fasta")
    expect_true(startsWith(readLines(csv, n = 1), ">"))
    expect_error(write_primers(primer.df, csv, "xlsx"), "FASTA")
})

test_that("only primers and templates are written", {
    use_ippolito()
    file <- tempfile(fileext = ".csv")
    expect_error(write_primers(list(opti = primer.df), file), "\\$opti")
    expect_error(write_primers(template.df, file), "set of templates")
    expect_error(write_templates(primer.df, file), "set of primers")
    expect_false(file.exists(file))
})

test_that("a compact table for ordering has one row per oligo", {
    use_ippolito()
    primers <- primer.df[1:6, ]
    file <- tempfile(fileext = ".csv")
    write_primers(primers, file, compact = TRUE)
    table <- read.csv(file, stringsAsFactors = FALSE)
    expect_equal(names(table), c("Name", "Sequence", "Direction", "Length",
        "Melting_Temperature", "Variants"))
    expect_equal(nrow(table), 6)
    expect_equal(table$Sequence, toupper(table$Sequence))
    expect_equal(table$Length, nchar(table$Sequence))
    expect_equal(table$Variants, sequence_degeneracies(table$Sequence))
    # one row per variant
    write_primers(primers, file, compact = TRUE, variants = TRUE)
    each <- read.csv(file, stringsAsFactors = FALSE)
    expect_equal(nrow(each), sum(table$Variants))
    expect_true(all(each$Variants == 1))
    expect_false(any(duplicated(each$Name)))
    expect_false(any(grepl("[^ACGT]", each$Sequence)))
    # an evaluated set has the melting temperatures
    evaluated <- suppressMessages(suppressWarnings(
        check_constraints(primers, template.df, settings)))
    write_primers(evaluated, file, compact = TRUE)
    expect_false(anyNA(read.csv(file)$Melting_Temperature))
    # one decimal, as the table goes to a supplier
    melting <- read.csv(file)$Melting_Temperature
    expect_equal(melting, round(melting, 1))
    expect_error(write_primers(primers, file, ftype = "FASTA", compact = TRUE),
        "CSV")
})

test_that("a primer given by sequence and direction can be added to a set", {
    use_ippolito()
    sequence <- "ACGTGCAGGTGCAGCTGG"
    for (word in c("fw", "Forward", "F")) {
        new <- Primers(data.frame(ID = "x", Sequence = sequence,
            Direction = word))
        expect_equal(c(new$Forward, new$Reverse, new$Direction),
            c(sequence, "", "fw"))
    }
    new <- Primers(data.frame(ID = "x", Sequence = sequence, Direction = "R"))
    expect_equal(c(new$Forward, new$Reverse, new$Direction),
        c("", sequence, "rev"))
    expect_false("Sequence" %in% names(new))
    expect_error(Primers(data.frame(ID = "x", Sequence = sequence)),
        "needs the column 'Direction'")
    expect_error(Primers(data.frame(ID = "x", Sequence = sequence,
        Direction = "up")), "Unknown primer direction: 'up'")
    expect_error(Primers(data.frame(ID = "x", Sequence = sequence,
        Forward = sequence, Direction = "fw")), "not both")
    # to a plain and to an evaluated set
    new <- Primers(data.frame(ID = "x", Sequence = sequence, Direction = "fw"))
    templates <- template.df[1:10, ]
    evaluated <- suppressMessages(suppressWarnings(
        check_constraints(primer.df[1:3, ], templates, settings)))
    for (set in list(primer.df[1:3, ], evaluated)) {
        both <- rbind(set, new)
        expect_equal(nrow(both), 4)
        expect_equal(unique(both$Run), set$Run[1])
        expect_true(all(names(set) %in% names(both)))
        checked <- suppressMessages(suppressWarnings(
            check_constraints(both, templates, settings)))
        expect_equal(primer_coverage(checked)$n_covered[1:3],
            primer_coverage(evaluated)$n_covered)
        expect_equal(nrow(primer_coverage(checked)), 4)
    }
})
