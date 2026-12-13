# Designs one primer set that detects every template of the Lassa set, from
# the template data frame that prepare_binding_regions.R made.
#
# Usage: Rscript design.R [templates dir]
# Environment variables (defaults in brackets):
#   SETTINGS   settings XML [settings.xml here, shipped as
#              inst/extdata/showcase/Lassa_virus_settings.xml: the preset
#              A_Taq_PCR_design with amplicon_max 1000 and the limits of
#              self and cross dimers at -9 kcal/mol (boundary -11)]
#   MAX_DEGEN  largest degeneracy of a primer                       [16]
#   TIMEOUT    seconds after which the design stops with what it has [3600]
#
# For detection only: the binding outside the binding regions is not
# evaluated at all (off.target = FALSE): no repair, no report, not in the score.

args <- commandArgs(trailingOnly = TRUE)
script_dir <- local({
    f <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
    if (length(f) == 1) dirname(normalizePath(f)) else getwd()
})

# the working directory with the data (raw sequences, the prepared files): not
# part of the package, see dev/lassa of the repository
work_dir <- file.path(normalizePath(file.path(script_dir, "..", ".."),
        mustWork = FALSE), "dev", "lassa")
in_dir <- if (length(args) >= 1) args[1] else work_dir
repo <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
if (file.exists(file.path(repo, "DESCRIPTION")) &&
        requireNamespace("devtools", quietly = TRUE)) {
    suppressMessages(devtools::load_all(repo, quiet = TRUE))
} else {
    suppressMessages(library(openPrimeR))
}

settings_file <- Sys.getenv("SETTINGS", file.path(script_dir, "settings.xml"))
settings <- read_settings(settings_file)
templates <- readRDS(file.path(in_dir, "templates_regions.rds"))

result <- design_primers(templates, "both", settings, required.cvg = 1,
    max.degen = as.integer(Sys.getenv("MAX_DEGEN", "16")),
    timeout = as.numeric(Sys.getenv("TIMEOUT", "3600")),
    off.target = FALSE)
saveRDS(result, file.path(in_dir, "design_result.rds"))
design_summary(result)
