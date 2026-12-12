# Binding regions defined by anchors, and their validation (ticket E5-07).

context("Binding regions")

some_templates <- function(n = 6) {
    env <- new.env()
    data(Ippolito, envir = env)
    template.df <- env$template.df[seq_len(n), ]
    template.df$InputSequence <- template.df$Sequence
    template.df
}

test_that("a motif is located with its position and mismatches", {
    templates <- some_templates()
    motif <- substr(templates$Sequence[1], 100, 119)
    sites <- locate_anchor(templates, motif, "fw", mismatches = 0)
    expect_equal(sites$template, templates$ID)
    expect_equal(sites$site_start[1], 100)
    expect_equal(sites$site_end[1], 119)
    expect_equal(sites$mismatches[1], 0)
    expect_equal(sites$status[1], "found")
    # one mismatch is found only if it is allowed
    changed <- paste0("A", substring(motif, 2))
    if (substr(motif, 1, 1) == "A") {
        changed <- paste0("C", substring(motif, 2))
    }
    strict <- locate_anchor(templates[1, ], changed, "fw", mismatches = 0)
    loose <- locate_anchor(templates[1, ], changed, "fw", mismatches = 1)
    expect_equal(strict$status, "missing")
    expect_true(is.na(strict$start))
    expect_equal(loose$site_start, 100)
    expect_equal(loose$mismatches, 1)
})

test_that("flanks make the region and stay inside the template", {
    templates <- some_templates(2)
    motif <- substr(templates$Sequence[1], 100, 119)
    sites <- locate_anchor(templates[1, ], motif, "fw", flank = c(10, 5))
    expect_equal(c(sites$start, sites$end), c(90, 124))
    width <- nchar(templates$Sequence[1])
    near <- locate_anchor(templates[1, ], motif, "fw", flank = c(500, 5000))
    expect_equal(c(near$start, near$end), c(1, width))
    expect_error(locate_anchor(templates, motif, flank = c(-1, 0)))
    expect_error(locate_anchor(templates, ""))
})

test_that("a reverse primer is located on the reverse strand", {
    templates <- some_templates(2)
    site <- substr(templates$Sequence[1], 200, 219)
    primer <- as.character(Biostrings::reverseComplement(
        Biostrings::DNAString(toupper(site))))
    sites <- locate_anchor(templates[1, ], primer, "rev")
    expect_equal(c(sites$site_start, sites$site_end), c(200, 219))
    # not on the forward strand
    expect_equal(locate_anchor(templates[1, ], primer, "fw")$status,
        "missing")
})

test_that("a repeated anchor is reported as ambiguous", {
    templates <- some_templates(1)
    motif <- "ACGTTGCAAGGCTTCGATCG"
    sequence <- paste0(strrep("A", 30), motif, strrep("T", 30), motif,
        strrep("A", 30))
    templates$Sequence <- sequence
    templates$InputSequence <- sequence
    sites <- locate_anchor(templates, motif, "fw")
    expect_equal(sites$status, "ambiguous")
    expect_equal(sites$sites, 2)
    expect_equal(sites$site_start, 31)
})

test_that("located anchors become the binding regions", {
    templates <- some_templates(4)
    motif <- substr(templates$Sequence[1], 100, 119)
    sites <- locate_anchor(templates, motif, "fw", mismatches = 2,
        flank = c(0, 10))
    assigned <- assign_binding_regions(templates, sites, NULL)
    found <- sites$status != "missing"
    expect_equal(assigned$Allowed_Start_fw[found], sites$start[found])
    expect_equal(assigned$Allowed_End_fw[found], sites$end[found])
    expect_equal(assigned$Allowed_fw[found],
        substring(templates$Sequence, sites$start, sites$end)[found])
    expect_true(all(is.na(assigned$Allowed_Start_fw[!found])))
    # the reverse region, with the forward one kept
    reverse <- sites
    reverse$start <- reverse$start + 50
    reverse$end <- reverse$end + 50
    both <- assign_binding_regions(assigned, NULL, reverse)
    expect_equal(both$Allowed_Start_rev[found], reverse$start[found])
    expect_equal(both$Allowed_Start_fw[found], sites$start[found])
    # anchors of other templates are refused
    other <- sites
    other$template <- paste0("x", other$template)
    expect_error(assign_binding_regions(templates, other, NULL))
})

test_that("missing, short and outlying regions are reported", {
    templates <- some_templates(6)
    start <- c(58, 58, 58, 58, 58, 300)
    end <- c(87, 87, 60, NA, 87, 330)
    templates$Allowed_Start_fw <- start
    templates$Allowed_End_fw <- end
    templates$Allowed_fw <- "x"
    run <- function() validate_binding_regions(templates, "fw", min.length = 20)
    expect_warning(checked <- run(), "missing")
    expect_equal(checked$status,
        c("ok", "ok", "too short", "missing", "ok", "outlying"))
    expect_equal(checked$length[1], 30)
    expect_silent(validate_binding_regions(templates[c(1, 2, 5), ], "fw"))
})

test_that("an interval of a reference is translated to alignment columns", {
    templates <- some_templates(2)
    templates$InputSequence[1] <- paste0("--", templates$Sequence[1])
    # two gap columns come first
    expect_equal(reference_columns(templates, templates$ID[1], c(1, 10)),
        c(3, 12))
    expect_error(reference_columns(templates, "none", c(1, 10)))
    expect_error(reference_columns(templates, templates$ID[1], c(10, 5000)))
})

test_that("area 8: IDs that start with track or browser are kept", {
    file <- tempfile(fileext = ".bed")
    writeLines(c("track name=x", "track_A\t0\t30", "browser_B\t0\t30"), file)
    fields <- openPrimeR:::read_table_lines(file, 3)
    expect_length(fields, 2)
})
