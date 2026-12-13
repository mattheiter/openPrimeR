# Ranks intervals of FR1 by how few forward primers cover the OAS IGHV templates
# (suggest_binding_regions), to find
# a subset of FR1 for the design: designing over the whole of FR1 is slower than
# over a short window.
# Rscript suggest_fr1_region.R <library> [n templates, default all] [output csv,
# default work/fr1_regions.csv]
# Run with limits, e.g.  ( ulimit -v 6000000; timeout 3600 Rscript
# suggest_fr1_region.R <lib> 5000 )
# The ranking is a proxy (greedy cover of single windows, 3' end not required to
# match): check the chosen window with
# a design on a subset against the whole of FR1 before using it (see
# design_oas_ighv.R, WINDOW argument).
args <- commandArgs(TRUE)
lib <- args[1]
n <- if (length(args) > 1) as.integer(args[2]) else Inf
script <- grep("--file=", commandArgs(FALSE), value = TRUE)
here <- dirname(normalizePath(sub("--file=", "", script)))
out <- if (length(args) > 2) {
    args[3]
} else {
    file.path(here, "work", "fr1_regions.csv")
}
suppressMessages(library(openPrimeR, lib.loc = lib))

# nolint start: object_name_linter
FASTA <- file.path(here, "oas_human_ighv_openprimer.fasta")
WIN_LEN <- 20L      # length of the candidate primers
WIDTH <- 20L        # positions where a primer may start, per interval
STEP <- 3L          # distance of the interval starts (one codon)
MISMATCHES <- 3L    # as allowed_mismatches of the design settings
SIZE <- 20L         # set size at which the coverage is reported
SEED <- 1L
# nolint end

templates <- suppressWarnings(suppressMessages(read_templates(FASTA)))
if (n < nrow(templates)) { # random subset, the same on every run
    set.seed(SEED)
    templates <- templates[sort(sample(nrow(templates), n)), ]
}
fr1_end <- as.integer(sub(".*fr1_end=([0-9]+).*", "\\1", templates$Header))
stopifnot(!anyNA(fr1_end))
regions <- data.frame(template = templates$ID, direction = "fw", start = 1L,
    end = pmin(fr1_end, templates$Sequence_Length))
templates <- suppressMessages(assign_binding_regions(templates,
        regions = regions, expressed.fw = FALSE, expressed.rev = FALSE))
cat("templates", nrow(templates), "| FR1 length",
    paste(range(fr1_end), collapse = "-"), "\n")
t <- system.time(res <- suggest_binding_regions(templates, "fw",
        win.len = WIN_LEN, width = WIDTH, mismatches = MISMATCHES, extend = 0,
        step = STEP, size = SIZE))[["elapsed"]]
cat(sprintf("%d intervals in %.0f s\n", nrow(res), t))
write.csv(res, out, row.names = FALSE)
shown <- c("rank", "start", "end", "covered", "primers", "lower_bound",
    "coverage", "windows")
print(utils::head(res[, shown], 10), row.names = FALSE)
