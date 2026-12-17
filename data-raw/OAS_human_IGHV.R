# The OAS human IGHV showcase data set (ticket P01-03): 19,464 V segments of
# human heavy chains from 5' RACE (template switch) libraries of the Observed
# Antibody Space, as templates for forward primers in framework region 1 (FR1)
# for the detection of IGH rearrangements, and the primer set that
# design_primers() made for them. Run from the package root, after the scripts
# of data-raw/oas_ighv (see the README there) have made the FASTA file and the
# design has run (design_oas_ighv.R):
#   Rscript data-raw/OAS_human_IGHV.R [work dir, default dev/oas_ighv]
# It writes data/OAS_human_IGHV.rda, inst/extdata/showcase/
# OAS_human_IGHV_primers.fasta and OAS_human_IGHV_design.txt. The partner
# primers of the design are the file OAS_human_IGHV_partners.fasta (the three
# JH primers of Scheijen et al. 2019, doi 10.1038/s41375-019-0508-7).
#
# The binding region of every template is its FR1: position 1 to the last base
# of FR1 (fr1_end in the FASTA header, the annotation of OAS), not expressed
# (a detection assay). The same columns design_oas_ighv.R set.
args <- commandArgs(TRUE)
work <- if (length(args) > 0) args[1] else file.path("dev", "oas_ighv")
suppressMessages(if (requireNamespace("pkgload", quietly = TRUE)) {
    pkgload::load_all(quiet = TRUE)
} else {
    library(openPrimeR)
})
quiet <- function(x) suppressWarnings(suppressMessages(x))

templates <- quiet(read_templates(
    file.path(work, "oas_human_ighv_openprimer.fasta")))
fr1_end <- as.integer(sub(".*fr1_end=([0-9]+).*", "\\1", templates$Header))
stopifnot(!anyNA(fr1_end), all(fr1_end <= templates$Sequence_Length))
# the first framework region, which the primer replaces, is not expressed
regions <- data.frame(template = templates$ID, direction = "fw", start = 1L,
    end = fr1_end, expressed = FALSE)
templates <- quiet(assign_binding_regions(templates, regions = regions))
# the IGHV family (OAS annotation, family= of the header) is the group
templates$Group <- sub(".*family=([^ ]+).*", "\\1", templates$Header)
OAS_human_IGHV <- templates # nolint: object_name_linter.
stopifnot(validObject(OAS_human_IGHV), !anyDuplicated(OAS_human_IGHV$ID))
save(OAS_human_IGHV, file = file.path("data", "OAS_human_IGHV.rda"),
    compress = "xz", compression_level = 9)

# the primer set of the design on all templates and a record of that design
result <- readRDS(file.path(work, "work", "design_p04_19464.rds"))
# the designed primers; the partners (the JH primers) are in
# OAS_human_IGHV_partners.fasta
stopifnot(sum(result$opti$Partner) == 3)
primers <- result$opti[!result$opti$Partner, ]
primer_file <- file.path("inst", "extdata", "showcase",
    "OAS_human_IGHV_primers.fasta")
write_primers(primers, primer_file, "FASTA")
back <- quiet(read_primers(primer_file))
stopifnot(nrow(back) == nrow(primers))
# the set covers every template of the data set, with the settings of the design
settings_file <- system.file("extdata", "settings", "A_Taq_PCR_design.xml",
    package = "openPrimeR")
settings <- quiet(read_settings(settings_file))
checked <- quiet(check_constraints(back, OAS_human_IGHV, settings))
coverage <- set_summary(checked)$coverage
cat("coverage of the shipped primers:", coverage, "\n")
stopifnot(coverage == 1)

# the record of the design: how it was called, what it found
log_lines <- readLines(file.path(work, "work", "design_p04_rerun.log"))
seconds <- sub("design time ([0-9.]+) s", "\\1",
    grep("^design time", log_lines, value = TRUE))
header <- paste("Design of primers for OAS_human_IGHV",
    "(design_oas_ighv.R of data-raw/oas_ighv)")
window <- "(binding window: position 1 to the end of FR1 of each template)"
machine <- paste0("Design time: ", seconds, " s (Intel Core i7-10510U, ",
    "4 cores, 16 GB; the design of ", format(Sys.Date()),
    ", log design_p04_rerun.log)")
record <- c(
    header,
    paste("Date:", format(Sys.Date())),
    paste("Templates:", nrow(OAS_human_IGHV), window),
    "Call: design_primers(templates, 'fw', settings, required.cvg = 1,",
    "    max.degen = 16, max.primers = 0, timeout = 10800,",
    "    partners = <OAS_human_IGHV_partners.fasta, read with partner = TRUE>)",
    "Settings: A_Taq_PCR_design.xml; Expressed_fw = FALSE (detection assay)",
    machine,
    "",
    capture.output(invisible(design_summary(result)))
)
record_file <- file.path("inst", "extdata", "showcase",
    "OAS_human_IGHV_design.txt")
writeLines(record, record_file)
