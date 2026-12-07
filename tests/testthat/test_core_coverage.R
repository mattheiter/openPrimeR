testthat::local_edition(3)

basic_cvg <- function(templates, primers, mode = "both", mismatches = 1,
    other = 0, definition = "within") {
    openPrimeR:::evaluate.basic.cvg(templates, primers, mode, mismatches,
        other, definition)
}

# two templates of 40 nt: 11 has a forward site at 3 to 12 and a reverse site at
# 25 to 34, 12 has the forward site only, with one mismatch
sites_templates <- function() {
    data.frame(
        ID = c("a", "b"), Identifier = c(11L, 12L),
        Sequence = c(
            paste0("tt", "acgtacgtac", strrep("t", 12), "ggatccggat", "tttttt"),
            paste0("tt", "acgaacgtac", strrep("t", 28))),
        Allowed_Start_fw = c(1L, 20L), Allowed_End_fw = c(15L, 30L),
        Allowed_Start_rev = c(20L, 20L), Allowed_End_rev = c(40L, 40L),
        stringsAsFactors = FALSE)
}

sites_primers <- function() {
    data.frame(
        ID = c("p1", "p2", "p3"), Identifier = c("p1", "p2", "p3"),
        Forward = c("acgtacgtac", "acgtacgtac", ""),
        Reverse = c("", "atccggatcc", "atccggatcc"),
        Direction = c("fw", "both", "rev"), stringsAsFactors = FALSE)
}

test_that("basic coverage reports sites on and off target", {
    result <- basic_cvg(sites_templates(), sites_primers())
    expect_identical(result$primer_coverage, c(1L, 1L, 1L))
    expect_identical(result$Coverage_Ratio, c(0.5, 0.5, 0.5))
    expect_identical(result$Covered_Seqs, c("11", "11", "11"))
    expect_identical(result$Binding_Position_Start_fw, c("3", "3", ""))
    expect_identical(result$Binding_Position_End_fw, c("12", "12", ""))
    expect_identical(result$Binding_Position_Start_rev, c("", "25", "25"))
    expect_identical(result$Binding_Position_End_rev, c("", "34", "34"))
    expect_identical(result$Nbr_of_mismatches_fw, c("0", "0", ""))
    expect_identical(result$Mismatch_pos_fw, c("()", "()", ""))
    expect_identical(result$Binding_Region_Allowed, c("TRUE", "TRUE", "TRUE"))
    # relative to the end of the forward and the start of the reverse region
    expect_identical(result$Relative_Forward_Binding_Position_Start_fw,
        c("-13", "-13", ""))
    expect_identical(result$Relative_Reverse_Binding_Position_Start_rev,
        c("", "-6", "-6"))
    # the forward site of 12 lies outside its allowed region
    expect_identical(result$Off_Covered_Seqs, c("12", "", ""))
    expect_identical(result$Off_Binding_Position_Start_fw, c("3", "", ""))
    expect_identical(result$Off_Nbr_of_mismatches_fw, c("1", "", ""))
    expect_identical(result$Off_Mismatch_pos_fw, c("(4)", "", ""))
    expect_identical(result$Off_Binding_Region_Allowed, c("FALSE", "", ""))
    expect_identical(result$primer_specificity, c(0.5, 1, 1))
})

test_that("sites outside the region count as coverage if allowed to", {
    result <- basic_cvg(sites_templates(), sites_primers(), other = 1)
    expect_identical(result$Covered_Seqs[1], "11,12")
    expect_identical(result$Binding_Region_Allowed[1], "TRUE,FALSE")
    expect_identical(result$Mismatch_pos_fw[1], "(),(4)")
    expect_identical(result$Off_Covered_Seqs[1], "12")
})

test_that("only the directions asked for are searched", {
    result <- basic_cvg(sites_templates(), sites_primers(), mode = "fw")
    expect_identical(result$primer_coverage, c(1L, 0L, 0L))
    expect_identical(result$Binding_Position_Start_rev, c("", "", ""))
})

test_that("primers without any site give empty entries", {
    primers <- sites_primers()[1, ]
    primers$Forward <- "cccccccccc"
    result <- basic_cvg(sites_templates(), primers, mismatches = 0)
    expect_identical(result$primer_coverage, 0L)
    expect_identical(result$Covered_Seqs, "")
    expect_identical(result$Mismatch_pos_fw, "")
    expect_identical(result$primer_specificity, 0)
})

test_that("primers that cannot be searched are named", {
    primers <- sites_primers()[1, ]
    primers$Forward <- strrep("a", 65)
    expect_error(basic_cvg(sites_templates(), primers), "p1")
})

# the best site of a primer on a template by Biostrings: fewest mismatches,
# then first start, among the matches that lie on the template
biostrings_best <- function(primer, template, k) {
    pattern <- Biostrings::DNAString(primer)
    subject <- Biostrings::DNAString(template)
    hits <- Biostrings::matchPattern(pattern, subject, max.mismatch = k,
        fixed = FALSE)
    starts <- BiocGenerics::start(hits)
    last <- nchar(template) - nchar(primer) + 1
    starts <- starts[starts >= 1 & starts <= last]
    if (length(starts) == 0) {
        return(NULL)
    }
    positions <- lapply(starts, function(at) {
        Biostrings::mismatch(pattern,
            Biostrings::Views(subject, at, width = nchar(primer)),
            fixed = FALSE)[[1]]
    })
    best <- which.min(lengths(positions))
    list(start = starts[best], positions = positions[[best]])
}

test_that("native sites agree with Biostrings on degenerate sequences", {
    set.seed(7)
    random <- function(length, codes) {
        paste(sample(codes, length, replace = TRUE), collapse = "")
    }
    plain <- c("A", "C", "G", "T")
    codes <- c(rep(plain, 20), "R", "Y", "S", "W", "K", "M", "B", "D")
    templates <- vapply(1:6, function(i) random(150, codes), character(1))
    for (direction in c("fw", "rev")) {
        strands <- templates
        if (direction == "rev") {
            strands <- openPrimeR:::core_reverse_complement(templates)
        }
        # cut from the strand that is searched, with two bases replaced
        primers <- vapply(1:20, function(i) {
            source <- strands[sample(length(strands), 1)]
            at <- sample(130, 1)
            primer <- strsplit(substr(source, at, at + 15), "")[[1]]
            primer[sample(16, 2)] <- sample(plain, 2, replace = TRUE)
            paste(primer, collapse = "")
        }, character(1))
        found <- openPrimeR:::core_binding_sites(primers, templates,
            rep(1L, 6), rep(150L, 6), direction, 4)
        sites <- found$sites
        position <- split(found$mismatch_position, factor(
            rep(seq_len(nrow(sites)), sites$mismatches),
            levels = seq_len(nrow(sites))))
        expected <- 0
        for (p in seq_along(primers)) {
            for (t in seq_along(templates)) {
                best <- biostrings_best(primers[p], strands[t], 4)
                row <- which(sites$primer == p & sites$template == t)
                expect_length(row, if (is.null(best)) 0 else 1)
                if (is.null(best) || length(row) != 1) {
                    next
                }
                expected <- expected + 1
                start <- best$start
                if (direction == "rev") {
                    start <- 150 - start - 16 + 2
                }
                expect_equal(sites$start[row], start)
                expect_equal(unname(position[[row]]), best$positions)
            }
        }
        expect_gt(expected, 15)
    }
})

test_that("coverage of a published primer set is the same as in v1", {
    data <- function(...) {
        system.file("extdata", "IMGT_data", ..., package = "openPrimeR")
    }
    fasta <- data("templates", "Homo_sapiens_IGL_functional_exon.fasta")
    # v1 reports every site of its search, whatever it does to the amino acids
    templates <- assign_binding_regions(read_templates(fasta),
        expressed.fw = FALSE, expressed.rev = FALSE)
    csv <- data("comparison", "primer_sets", "IGL", "IGL_openPrimeR2017.csv")
    primers <- read_primers(csv)
    primers <- primers[primers$Direction == "fw", ]
    # written by v1.30.1 with 7 mismatches, binding within the allowed region
    expected <- read.csv(file.path("reference", "v1_igl_basic_coverage.csv"),
        colClasses = "character")
    result <- basic_cvg(templates, primers, mode = "fw", mismatches = 7)
    for (column in setdiff(colnames(expected), "primer_specificity")) {
        expect_identical(as.character(result[[column]]), expected[[column]])
    }
    expect_equal(result$primer_specificity,
        as.numeric(expected$primer_specificity))
})

test_that("the amino_acid_rule option reproduces the counting of v1", {
    shipped_data <- function(...) {
        system.file("extdata", "IMGT_data", ..., package = "openPrimeR")
    }
    fasta <- shipped_data("templates",
        "Homo_sapiens_IGL_functional_exon.fasta")
    # expressed regions, as by default
    templates <- read_templates(fasta)
    assign <- function(x, ...) suppressWarnings(assign_binding_regions(x, ...))
    templates <- assign(templates, expressed.fw = TRUE)
    csv <- shipped_data("comparison", "primer_sets", "IGL",
        "IGL_openPrimeR2017.csv")
    primers <- read_primers(csv)
    primers <- primers[primers$Direction == "fw", ]
    cvg <- function(rule) {
        basic <- openPrimeR:::evaluate.basic.cvg
        quiet <- function(...) suppressWarnings(basic(...))
        quiet(templates, primers, "fw", 7, 0, "within",
            amino.acid.rule = rule)$primer_coverage
    }
    # the rule removes events by design, and the option brings them back
    expect_lt(sum(cvg(TRUE)), sum(cvg(FALSE)))
    off <- assign(templates, expressed.fw = FALSE, expressed.rev = FALSE)
    expected <- openPrimeR:::evaluate.basic.cvg(off, primers, "fw", 7, 0,
        "within")
    expect_equal(cvg(FALSE), expected$primer_coverage)
    # the option of the settings does the same, and is off by default
    data(Ippolito)
    expect_null(conOptions(settings)$amino_acid_rule)
    conOptions(settings)$amino_acid_rule <- 0
    expect_equal(conOptions(settings)$amino_acid_rule, 0)
    expect_true(validObject(settings))
})

test_that("the free energy gate removes sites that bind too weakly", {
    # three mismatches; thal gives -9.8 kcal/mol at 37 C for these conditions
    primer <- "cctgaactgcagctacac"
    template <- paste0("gggggg", "tcttaactgcagttacac", "gggggg")
    found <- function(cutoff) {
        gate <- list(cutoff = cutoff,
            concentrations = c(0, 0.0015, 0.05, 0, 8e-4, 2e-7, 1.28e-11))
        sites <- openPrimeR:::core_binding_sites(primer, template, 1,
            nchar(template), "fw", 3L, gate = gate)$sites
        nrow(sites)
    }
    expect_identical(found(NA_real_), 1L)
    expect_identical(found(-9.5), 1L)
    expect_identical(found(-11), 0L)
})
