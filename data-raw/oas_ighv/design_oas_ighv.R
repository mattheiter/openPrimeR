# Forward-primer design on the OAS human IGHV set (FR1 amplification, 5' RACE
# derived V segments).
# Rscript design_oas_ighv.R <library> [n templates, default all] [result prefix,
# default work/design] [window]
# window: "a-b" restricts the binding window to positions a..b of FR1 (e.g. a
# suggestion of suggest_fr1_region.R);
#         default: the whole of FR1 of each template
# Run with limits, e.g.  ( ulimit -v 6000000; timeout 7200 Rscript
# design_oas_ighv.R <lib> )
# Use case: clinical detection of IGH rearrangements (clonality) by
# amplification from FR1. Forward primers may sit
# anywhere in FR1 (no anchoring at the first base) but must not extend beyond
# FR1; the reverse primers are partners
# of the design (see below). The binding window is therefore a limit
# (allowed_region_definition = within), not an anchor.
# The window is the whole of FR1 of each template: position 1 to fr1_end (from
# the FASTA header, OAS annotation).
# Every parameter of the call is set below, none is left to a default that may
# change.
args <- commandArgs(TRUE)
lib <- args[1]
n <- if (length(args) > 1) as.integer(args[2]) else Inf
script <- grep("--file=", commandArgs(FALSE), value = TRUE)
here <- dirname(normalizePath(sub("--file=", "", script)))
prefix <- if (length(args) > 2) args[3] else file.path(here, "work", "design")
suppressMessages(library(openPrimeR, lib.loc = lib))

## ---- parameters
# nolint start: object_name_linter
# templates: FR1 to FR3, no leader
FASTA <- file.path(here, "oas_human_ighv_openprimer.fasta")
# shipped Taq PCR settings
SETTINGS <- system.file("extdata", "settings", "A_Taq_PCR_design.xml",
    package = "openPrimeR", lib.loc = lib)
DIRECTION <- "fw"        # forward primers in FR1 only
WINDOW <- if (length(args) > 3) {
    as.integer(strsplit(args[4], "-")[[1]])
} else {
    c(1L, NA)
}
# allowed binding window: FR1 start to FR1 end of each template (fr1_end in
# the header)
WINDOW_START <- WINDOW[1]
REQUIRED_CVG <- 1        # every template must be covered
MAX_DEGEN <- 16          # maximal degeneracy of a primer
MAX_PRIMERS <- 0         # no limit on the number of primers
# detection assay: the primer region is not translated, so a mismatch need not
# keep the amino acid (TRUE would add that constraint and give many more
# primers)
EXPRESSED <- FALSE
TIMEOUT <- 10800         # seconds
# nolint end

## ---- templates
settings <- suppressMessages(read_settings(SETTINGS))
templates <- suppressWarnings(suppressMessages(read_templates(FASTA)))
templates <- templates[seq_len(min(n, nrow(templates))), ]
fr1_end <- as.integer(sub(".*fr1_end=([0-9]+).*", "\\1", templates$Header))
stopifnot(!anyNA(fr1_end))
window_end <- if (is.na(WINDOW[2])) Inf else WINDOW[2]
regions <- data.frame(template = templates$ID, direction = DIRECTION,
    start = WINDOW_START,
    end = as.integer(pmin(templates$Sequence_Length, fr1_end, window_end)),
    expressed = EXPRESSED)
templates <- suppressWarnings(suppressMessages(
    assign_binding_regions(templates, regions = regions)))
cat("templates", nrow(templates), "| direction", DIRECTION,
    "| window 1 to FR1 end", paste(range(fr1_end), collapse = "-"),
    "| max.degen", MAX_DEGEN, "| expressed", EXPRESSED,
    "| required.cvg", REQUIRED_CVG, "| settings", basename(SETTINGS), "\n")
# IGHV family from the header
fam <- sub(".*family=([^ ]+).*", "\\1", templates$Header)
print(table(fam))
## ---- design
# The reverse primers of the assay, in the joining (J) region, are not part of
# the templates: the three JH primers of the EuroClonality-NGS assay (Scheijen
# et al. 2019, Leukemia, doi 10.1038/s41375-019-0508-7, supplement) are partner
# primers (ticket P04-02). The design replaces forward primers that form a
# dimer or an unintended product with them.
partners <- suppressMessages(read_primers(system.file("extdata", "showcase",
    "OAS_human_IGHV_partners.fasta", package = "openPrimeR", lib.loc = lib),
    direction = "rev", partner = TRUE))
designed <- function() {
    design_primers(templates, DIRECTION, settings,
        required.cvg = REQUIRED_CVG, max.degen = MAX_DEGEN,
        max.primers = MAX_PRIMERS, timeout = TIMEOUT, partners = partners)
}
t <- system.time(result <- suppressWarnings(suppressMessages(
    designed())))[["elapsed"]]
cat(sprintf("design time %.1f s\n", t))
saveRDS(result, paste0(prefix, "_", nrow(templates), ".rds"))
write.csv(result$opti, paste0(prefix, "_", nrow(templates), "_primers.csv"),
    row.names = FALSE)
cat("primers", nrow(result$opti), "\n")
print(design_summary(result))
