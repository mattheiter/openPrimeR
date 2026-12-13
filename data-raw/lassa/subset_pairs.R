# Which subsets of the designed primer set keep the detection? For each size k
# the k forward and k reverse primers that give the most templates a forward
# and a reverse binding site with an allowed amplicon (exact search over all
# subsets of both directions).
#
# Usage: Rscript subset_pairs.R [templates dir]
# Environment variable KMAX: the largest subset size per direction [6]
# Writes subsets_summary.csv (one row per k), subsets_primers.csv (the
# primers of each subset) and final_primers.csv (the chosen set, see below) to
# the templates dir.
#
# NOTE: the numbers below are from the design on 1,443 templates, before
# prepare_binding_regions.R left out the 7 L templates whose windows lie out of
# order (1,436 remain, the data set Lassa_virus). Run design.R and this script
# again on the 1,436 to confirm them.
# DECISION (2026-12-13, maintainer): the final set has 5 primers per direction
# (10 in all), chosen from the 10 forward and 11 reverse primers of design.R.
# On the 1,443 templates (768 S, 675 L; amplicon 70-1,000 bp) it gives 1,415
# templates (98.1%) a forward and a reverse site with an allowed amplicon, 24
# fewer than the full set of 21 primers (1,439), at about half the primers.
# The next pair adds about 10 templates (6 per direction: 1,425, 98.8%), the
# melting spread stays at 4.0 C. Smaller sets lose much more: 3 per direction
# 1,362 (94.4%), 2 per direction 1,300 (90.1%). The first pair covers only S;
# the L segment is where further primers still help. Change `final_k` to take
# another size (KMAX must not be smaller).
final_k <- 5L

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
kmax <- max(as.integer(Sys.getenv("KMAX", "6")), final_k)
repo <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
suppressMessages(devtools::load_all(repo, quiet = TRUE))

res <- readRDS(file.path(in_dir, "design_result.rds"))
tpl <- readRDS(file.path(in_dir, "templates_regions.rds"))
settings <- read_settings(file.path(script_dir, "settings.xml"))
info <- read.csv(file.path(in_dir, "templates_info.csv"),
    stringsAsFactors = FALSE)
segment <- info$Segment[match(sub("^>", "", tpl$ID), info$ID)]
range <- c(conOptions(settings)$amplicon_min, conOptions(settings)$amplicon_max)

opti <- res$opti
ev <- suppressMessages(suppressWarnings(
    openPrimeR:::find_binding_events(opti, tpl, settings)))
ev <- ev[ev$status == "binds", ]
ids <- as.character(tpl$ID)
fw_ids <- as.character(opti$ID[opti$Forward != ""])
rev_ids <- as.character(opti$ID[opti$Reverse != ""])
nt <- length(ids)

# ok[p, q, t]: forward primer p and reverse primer q give an allowed amplicon
# on template t
ok <- array(FALSE, c(length(fw_ids), length(rev_ids), nt))
for (t in seq_len(nt)) {
    e <- ev[ev$template == ids[t], ]
    for (p in seq_along(fw_ids)) {
        s <- e$start[e$primer == fw_ids[p] & e$direction == "fw"]
        if (length(s) == 0) next
        for (q in seq_along(rev_ids)) {
            r <- e$end[e$primer == rev_ids[q] & e$direction == "rev"]
            if (length(r) == 0) next
            w <- outer(r, s, "-") + 1
            ok[p, q, t] <- any(w >= range[1] & w <= range[2])
        }
    }
}
cat(sprintf("%d templates, %d forward and %d reverse primers; amplicon %d-%d\n",
        nt, length(fw_ids), length(rev_ids), range[1], range[2]))
cat(sprintf("full set: %d templates with an allowed amplicon\n",
        sum(apply(ok, 3, any))))

subsets <- function(n, k) t(utils::combn(n, k))
tm <- opti$melting_temp[match(c(fw_ids, rev_ids), as.character(opti$ID))]
rows <- list()
chosen <- list()
for (k in seq_len(min(kmax, length(fw_ids), length(rev_ids)))) {
    fwk <- subsets(length(fw_ids), k)
    rvk <- subsets(length(rev_ids), k)
    rv_ind <- matrix(0, nrow(rvk), length(rev_ids))
    for (i in seq_len(nrow(rvk))) rv_ind[i, rvk[i, ]] <- 1
    best <- list(n = -1)
    for (i in seq_len(nrow(fwk))) {
        # a[q, t]: some forward primer of the subset pairs with q on t
        a <- apply(ok[fwk[i, ], , , drop = FALSE], c(2, 3), any) * 1
        covered <- rowSums((rv_ind %*% a) > 0)
        j <- which.max(covered)
        if (covered[j] > best$n) {
            best <- list(n = covered[j], fw = fwk[i, ], rev = rvk[j, ])
        }
    }
    hit <- apply(ok[best$fw, best$rev, , drop = FALSE], 3, any)
    idx <- c(best$fw, length(fw_ids) + best$rev)
    rows[[k]] <- data.frame(k = k, primers = 2 * k, covered = best$n,
        share = round(best$n / nt, 4),
        S = sum(hit & segment %in% "S"), S_of = sum(segment %in% "S"),
        L = sum(hit & segment %in% "L"), L_of = sum(segment %in% "L"),
        melting_spread = round(max(tm[idx]) - min(tm[idx]), 1))
    chosen[[k]] <- data.frame(k = k,
        direction = rep(c("fw", "rev"), each = k),
        ID = c(fw_ids[best$fw], rev_ids[best$rev]),
        sequence = c(as.character(opti$Forward[match(fw_ids[best$fw],
                        as.character(opti$ID))]),
            as.character(opti$Reverse[match(rev_ids[best$rev],
                        as.character(opti$ID))])))
    cat(sprintf("k = %d: %d templates (%.1f%%)\n", k, best$n,
            100 * best$n / nt))
}
summary <- do.call(rbind, rows)
full <- sum(apply(ok, 3, any))
summary$lost_vs_full <- full - summary$covered
write.csv(summary, file.path(in_dir, "subsets_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, chosen), file.path(in_dir, "subsets_primers.csv"),
    row.names = FALSE)
write.csv(chosen[[final_k]], file.path(in_dir, "final_primers.csv"),
    row.names = FALSE)
final_file <- file.path(in_dir, "final_primers.csv")
cat(sprintf("Final set: %d primers per direction -> %s\n", final_k, final_file))
print(summary, row.names = FALSE)
