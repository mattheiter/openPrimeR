# Looks for regions of the Lassa virus templates where primers can be
# designed: for each gene (GPC, NP, Z, L), the gene is the allowed region and
# suggest_binding_regions() ranks intervals in it by how few primers cover the
# templates (mismatches allowed, 3' end not required to match).
#
# Usage: Rscript suggest_regions.R [templates dir] [output dir]
#   templates dir  the output of prepare_templates.R (default: dev/lassa of the
#   repository)
#   output dir     default: <templates dir>/regions
# Settings through environment variables (defaults in brackets):
#   GENES      comma separated subset of GPC,NP,Z,L          [all]
#   WIN_LEN    length of the candidate primers               [20]
#   WIDTH      width of the intervals, in bases              [200]
#   STEP       distance of the starts of the intervals       [50]
#   MISMATCHES mismatches up to which a primer covers        [2]
#   MAX_TEMPLATES  templates per gene, a random sample if more; for a quick
#                  test only                                  [all]
#
# Positions in the result are offsets in bases from the start of the gene on
# the template strand ("fw") or from its end, counted on the reverse strand
# ("rev"). Genes are on the strand of the templates (GPC, Z) or on the
# complementary one (NP, L), see prepare_templates.R. Binding is not restricted
# to the coding sense: the templates are RNA to detect, not proteins to express.
#
# Every call has a time limit so that a long run cannot hold the machine:
# TIME_LIMIT seconds per gene and direction [1800].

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
out_dir <- if (length(args) >= 2) args[2] else file.path(in_dir, "regions")
env <- function(name, default) {
    v <- Sys.getenv(name, "")
    if (nzchar(v)) v else default
}
genes <- strsplit(env("GENES", "GPC,NP,Z,L"), ",")[[1]]
win_len <- as.integer(env("WIN_LEN", "20"))
width <- as.integer(env("WIDTH", "200"))
step <- as.integer(env("STEP", "50"))
mismatches <- as.integer(env("MISMATCHES", "2"))
max_templates <- as.integer(env("MAX_TEMPLATES", "0"))
time_limit <- as.integer(env("TIME_LIMIT", "1800"))

# the package: the working tree when run inside the repository (the installed
# one may be older), else the installed one
repo <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
if (file.exists(file.path(repo, "DESCRIPTION")) &&
        requireNamespace("devtools", quietly = TRUE)) {
    suppressMessages(devtools::load_all(repo, quiet = TRUE))
} else {
    suppressMessages(library(openPrimeR))
}

fasta <- file.path(in_dir, "templates.fasta")
gff_file <- file.path(in_dir, "templates_genes.gff3")
for (f in c(fasta, gff_file)) {
    if (!file.exists(f)) {
        stop("'", f, "' not found: run prepare_templates.R first.")
    }
}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

templates <- read_templates(fasta)
cat(sprintf("%d templates read\n", nrow(templates)))

# the genes of the templates as a table: template, gene, start, end
gff <- read.table(gff_file, sep = "\t", comment.char = "#", quote = "",
    stringsAsFactors = FALSE,
    col.names = c("template", "source", "type", "start", "end", "score",
        "strand", "phase", "attributes"))
gff$gene <- sub(".*Name=([^;]+).*", "\\1", gff$attributes)

limited <- function(expr) {
    setTimeLimit(elapsed = time_limit, transient = TRUE)
    on.exit(setTimeLimit(elapsed = Inf))
    expr
}

summary_rows <- list()
for (gene in genes) {
    rows <- gff[gff$gene == gene, ]
    # read_templates keeps the '>' of the header in some versions
    sub_templates <- templates[match(rows$template,
            sub("^>", "", templates$ID)), ]
    ok <- !is.na(sub_templates$ID)
    rows <- rows[ok, ]
    sub_templates <- sub_templates[ok, ]
    if (max_templates > 0 && nrow(sub_templates) > max_templates) {
        set.seed(1)
        pick <- sort(sample(nrow(sub_templates), max_templates))
        rows <- rows[pick, ]
        sub_templates <- sub_templates[pick, ]
    }
    if (nrow(sub_templates) < 2) {
        cat(sprintf("%s: too few templates (%d), skipped\n", gene,
                nrow(sub_templates)))
        next
    }
    cat(sprintf("\n== %s: %d templates, gene length median %d\n", gene,
            nrow(sub_templates), as.integer(median(rows$end - rows$start + 1))))
    # the gene is the allowed region in both directions
    regions <- rbind(
        data.frame(template = rows$template, direction = "fw",
            start = rows$start, end = rows$end),
        data.frame(template = rows$template, direction = "rev",
            start = rows$start, end = rows$end))
    sub_templates <- assign_binding_regions(sub_templates, regions = regions,
        expressed.fw = FALSE, expressed.rev = FALSE)
    for (direction in c("fw", "rev")) {
        t0 <- Sys.time()
        res <- try(limited(suggest_binding_regions(sub_templates, direction,
                    win.len = win_len, width = width, mismatches = mismatches,
                    extend = 0, step = step)), silent = TRUE)
        if (inherits(res, "try-error")) {
            cat(sprintf("%s %s: failed: %s", gene, direction,
                    conditionMessage(attr(res, "condition"))))
            next
        }
        res$gene <- gene
        res$direction <- direction
        res$templates <- nrow(sub_templates)
        csv <- file.path(out_dir, sprintf("regions_%s_%s.csv", gene, direction))
        write.csv(res, csv, row.names = FALSE)
        elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        cat(sprintf("%s %s: %d intervals in %.0f s; best:\n", gene, direction,
                nrow(res), elapsed))
        shown <- c("rank", "start", "end", "covered", "primers", "lower_bound",
            "coverage", "windows")
        print(utils::head(res[, shown], 5), row.names = FALSE)
        summary_rows[[length(summary_rows) + 1]] <- utils::head(res, 10)
    }
}
if (length(summary_rows) > 0) {
    top <- do.call(rbind, summary_rows)
    write.csv(top, file.path(out_dir, "regions_top10.csv"), row.names = FALSE)
    cat(sprintf("\nTables written to %s\n", out_dir))
}
