# Writes the shipped primer set of the Lassa showcase and the record of its
# design from the result of design.R (dev/lassa/design_result.rds). Run from the
# package root after design.R:
#   Rscript data-raw/lassa/write_showcase_files.R [templates dir]
# (the templates dir defaults to dev/lassa)
# It writes inst/extdata/showcase/Lassa_virus_primers.fasta and
# Lassa_virus_design.txt (the design time is read from DESIGN_SECONDS), and
# copies the settings of the design to Lassa_virus_settings.xml.
args <- commandArgs(trailingOnly = TRUE)
work <- if (length(args) > 0) args[1] else file.path("dev", "lassa")
suppressMessages(if (requireNamespace("pkgload", quietly = TRUE)) {
    pkgload::load_all(quiet = TRUE)
} else {
    library(openPrimeR)
})
quiet <- function(x) suppressWarnings(suppressMessages(x))
shown <- file.path("inst", "extdata", "showcase")
result <- readRDS(file.path(work, "design_result.rds"))
primers <- result$opti
primer_file <- file.path(shown, "Lassa_virus_primers.fasta")
write_primers(primers, primer_file, "FASTA")
back <- quiet(read_primers(primer_file))
stopifnot(nrow(back) == nrow(primers))
file.copy(file.path("data-raw", "lassa", "settings.xml"),
    file.path(shown, "Lassa_virus_settings.xml"), overwrite = TRUE)
# the set covers every template of the data set, with the settings of the design
data(Lassa_virus, envir = environment())
settings <- quiet(read_settings(file.path(shown, "Lassa_virus_settings.xml")))
checked <- quiet(check_constraints(back, Lassa_virus, settings))
coverage <- set_summary(checked)$coverage
cat("coverage of the shipped primers:", coverage, "\n")
stopifnot(coverage == 1)
record <- c(
    "Design of primers for Lassa_virus (data-raw/lassa/design.R)",
    paste("Date:", format(Sys.Date())),
    paste("Templates:", nrow(Lassa_virus), "(the data set)"),
    "Call: design_primers(templates, 'both', settings, required.cvg = 1,",
    "    max.degen = 16, timeout = 3600, off.target = FALSE)",
    "Settings: Lassa_virus_settings.xml",
    paste0("Design time: ", Sys.getenv("DESIGN_SECONDS", "not recorded"),
        " s (Intel Core i7-10510U, 4 cores, 16 GB)"),
    "",
    capture.output(invisible(design_summary(result)))
)
writeLines(record, file.path(shown, "Lassa_virus_design.txt"))
