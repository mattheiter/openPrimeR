# Builds the template data frame with binding regions for the design of one
# primer set that detects every template, whatever the gene.
#
# A template has one forward and one reverse region, so the regions are chosen
# per segment (S, L): for each segment the best forward and the best reverse
# interval of suggest_regions.R, in genes that the templates of the segment
# have, such that the forward interval lies upstream of the reverse one and the
# amplicon has a usable length. Both segments end up in one data frame.
#
# Usage: Rscript prepare_binding_regions.R [templates dir]
# Needs the output of prepare_templates.R and of suggest_regions.R (the
# directory regions/ in the templates dir). Writes to the templates dir:
#   templates_regions.rds    the Templates object with binding regions
#   regions_selected.csv     the chosen intervals per segment
#   regions_table.csv        the binding regions of every template
#   templates_excluded.csv   templates left out, with the reason
# Settings through environment variables (defaults in brackets):
#   MIN_GENE_SHARE  a gene is used if this share of the templates of the
#                   segment has it annotated                           [0.9]
#   MIN_AMPLICON, MAX_AMPLICON  amplicon length at the median template [100,
#   1000]
#   TOP             intervals per gene and direction that are paired   [20]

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
env <- function(name, default) as.numeric(Sys.getenv(name, default))
min_share <- env("MIN_GENE_SHARE", "0.9")
min_amplicon <- env("MIN_AMPLICON", "100")
max_amplicon <- env("MAX_AMPLICON", "1000")
top_n <- env("TOP", "20")

repo <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
if (file.exists(file.path(repo, "DESCRIPTION")) &&
        requireNamespace("devtools", quietly = TRUE)) {
    suppressMessages(devtools::load_all(repo, quiet = TRUE))
} else {
    suppressMessages(library(openPrimeR))
}

path <- function(...) file.path(in_dir, ...)
for (f in c("templates.fasta", "templates_info.csv", "templates_genes.gff3",
        "regions")) {
    if (!file.exists(path(f))) {
        stop("'", path(f), "' not found: run prepare_templates.R and ",
            "suggest_regions.R first.")
    }
}

suppressWarnings(templates <- read_templates(path("templates.fasta")))
key <- sub("^>", "", templates$ID)
info <- read.csv(path("templates_info.csv"), stringsAsFactors = FALSE)
segment <- info$Segment[match(key, info$ID)]
gff <- read.table(path("templates_genes.gff3"), sep = "\t",
    comment.char = "#", quote = "", stringsAsFactors = FALSE,
    col.names = c("template", "source", "type", "start", "end", "score",
        "strand", "phase", "attributes"))
gff$gene <- sub(".*Name=([^;]+).*", "\\1", gff$attributes)
# gene positions of each template, one column pair per gene
gene_pos <- function(gene) {
    g <- gff[gff$gene == gene, ]
    i <- match(key, g$template)
    data.frame(start = g$start[i], end = g$end[i])
}
genes <- c("GPC", "NP", "Z", "L")
pos <- setNames(lapply(genes, gene_pos), genes)

selected <- list()
for (seg in c("S", "L")) {
    in_seg <- which(segment == seg)
    if (length(in_seg) == 0) next
    share <- vapply(genes, function(g) mean(!is.na(pos[[g]]$start[in_seg])),
        numeric(1))
    use <- names(share)[share >= min_share]
    shares <- paste(sprintf("%s %.0f%%", names(share), 100 * share),
        collapse = ", ")
    cat(sprintf("\nSegment %s: %d templates; genes annotated in %s\n", seg,
            length(in_seg), shares))
    if (length(use) == 0) {
        cat("  no gene reaches MIN_GENE_SHARE, segment skipped\n")
        next
    }
    cand <- lapply(c("fw", "rev"), function(direction) {
        rows <- lapply(use, function(g) {
            f <- path("regions", sprintf("regions_%s_%s.csv", g, direction))
            if (!file.exists(f)) return(NULL)
            t <- read.csv(f, stringsAsFactors = FALSE)
            t <- t[order(t$rank), ]
            head(t[t$primers > 0, ], top_n)
        })
        t <- do.call(rbind, rows)
        # position at the median template of the segment
        gs <- vapply(t$gene, function(g) {
            median(pos[[g]]$start[in_seg], na.rm = TRUE)
        }, numeric(1))
        ge <- vapply(t$gene, function(g) {
            median(pos[[g]]$end[in_seg], na.rm = TRUE)
        }, numeric(1))
        if (direction == "fw") {
            t$from <- gs + t$start
            t$to <- gs + t$end
        } else {
            t$from <- ge - t$end
            t$to <- ge - t$start
        }
        t
    })
    fw <- cand[[1]]
    rv <- cand[[2]]
    pairs <- merge(data.frame(i = seq_len(nrow(fw))),
        data.frame(j = seq_len(nrow(rv))))
    pairs$amplicon <- rv$to[pairs$j] - fw$from[pairs$i] + 1
    pairs <- pairs[fw$to[pairs$i] < rv$from[pairs$j] &
            pairs$amplicon >= min_amplicon & pairs$amplicon <= max_amplicon, ]
    if (nrow(pairs) == 0) {
        cat("  no forward/reverse pair with a usable amplicon, skipped\n")
        next
    }
    # most templates with a candidate first, then the fewest primers
    pairs$covered <- fw$covered[pairs$i] * rv$covered[pairs$j]
    pairs$primers <- fw$primers[pairs$i] + rv$primers[pairs$j]
    pairs$coverage <- fw$coverage[pairs$i] * rv$coverage[pairs$j]
    pairs <- pairs[order(-round(pairs$covered, 4), pairs$primers,
            -pairs$coverage, pairs$amplicon), ]
    best <- pairs[1, ]
    f <- fw[best$i, ]
    r <- rv[best$j, ]
    text <- paste0("  forward: %s %d-%d (%d primers), ",
        "reverse: %s %d-%d (%d primers), amplicon about %d\n")
    cat(sprintf(text, f$gene, f$start, f$end, f$primers,
            r$gene, r$start, r$end, r$primers, best$amplicon))
    selected[[seg]] <- data.frame(segment = seg,
        fw_gene = f$gene, fw_start = f$start, fw_end = f$end,
        fw_primers = f$primers, fw_covered = f$covered,
        rev_gene = r$gene, rev_start = r$start, rev_end = r$end,
        rev_primers = r$primers, rev_covered = r$covered,
        amplicon = best$amplicon, stringsAsFactors = FALSE)
}
if (length(selected) == 0) stop("No binding regions could be chosen.")
selected <- do.call(rbind, selected)
write.csv(selected, path("regions_selected.csv"), row.names = FALSE)

# the region of each template from its own gene positions
tab <- list()
excluded <- data.frame(template = character(0), reason = character(0))
for (k in seq_along(templates$ID)) {
    sel <- selected[selected$segment %in% segment[k], ]
    if (nrow(sel) == 0) {
        excluded <- rbind(excluded, data.frame(template = key[k],
                reason = "segment without selected regions"))
        next
    }
    fg <- pos[[sel$fw_gene]][k, ]
    rg <- pos[[sel$rev_gene]][k, ]
    if (anyNA(c(fg$start, rg$start))) {
        excluded <- rbind(excluded, data.frame(template = key[k],
                reason = sprintf("gene %s or %s not annotated", sel$fw_gene,
                    sel$rev_gene)))
        next
    }
    n <- nchar(templates$Sequence[k])
    fw_s <- fg$start + sel$fw_start
    fw_e <- min(fg$start + sel$fw_end, fg$end, n)
    rv_e <- rg$end - sel$rev_start
    rv_s <- max(rg$end - sel$rev_end, rg$start, 1)
    if (fw_s > fw_e || rv_s > rv_e) {
        excluded <- rbind(excluded, data.frame(template = key[k],
                reason = "gene shorter than the selected interval"))
        next
    }
    # a gene that starts at a later start codon (5' end missing) shifts the
    # windows: the reverse window then lies before the forward window
    if (fw_e >= rv_s) {
        excluded <- rbind(excluded, data.frame(template = key[k],
                reason = "reverse window not downstream of the forward window"))
        next
    }
    tab[[length(tab) + 1]] <- data.frame(
        template = key[k], direction = c("fw", "rev"),
        start = c(fw_s, rv_s), end = c(fw_e, rv_e))
}
tab <- do.call(rbind, tab)
write.csv(tab, path("regions_table.csv"), row.names = FALSE)
write.csv(excluded, path("templates_excluded.csv"), row.names = FALSE)

used <- match(unique(tab$template), key)
designed <- templates[used, ]
designed <- assign_binding_regions(designed, regions = tab,
    expressed.fw = FALSE, expressed.rev = FALSE)
saveRDS(designed, path("templates_regions.rds"))

cat(sprintf("\n%d templates with binding regions, %d excluded -> %s\n",
        nrow(designed), nrow(excluded), path("templates_regions.rds")))
if (nrow(excluded) > 0) print(table(excluded$reason))
print(table(segment[used]))
checks <- check_templates(designed, "both")
cat(sprintf("check_templates: %d findings\n", nrow(checks)))
if (nrow(checks) > 0) {
    print(data.frame(severity = checks$severity, check = checks$check,
            message = checks$message), right = FALSE)
}
