# Prepares the Lassa virus sequences for openPrimeR: one sequence is one
# template. Base R only.
#
# Usage: Rscript prepare_templates.R [input.fasta] [output dir]
#
# Writes to the output directory (default: dev/lassa of the repository):
#   templates.fasta      one record per sequence, header = ">accession.version"
#   templates_info.csv   one row per kept template: ID plus the NCBI metadata
#                        of raw_sequences.csv (segment, completeness, ...)
#   templates_genes.gff3 the genes (CDS of GPC, NP, Z, L) of each template, for
#                        interpreting results; not meant as binding regions
#   templates_dropped.csv  the sequences left out, with the reason
#
# Load with:  templates <- read_templates("templates.fasta")
# Sequences are brought to one orientation (see below), partial sequences
# are dropped (see min_segment_fraction), and of identical sequences only the
# first stays. One sequence is one template: nothing else is merged, and the L
# and S segments are not split (filter on templates_info.csv if one segment
# is wanted).

args <- commandArgs(trailingOnly = TRUE)
script_dir <- local({
    f <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
    if (length(f) == 1) dirname(normalizePath(f)) else getwd()
})

# the working directory with the data (raw sequences, the prepared files): not
# part of the package, see dev/lassa of the repository
work_dir <- file.path(normalizePath(file.path(script_dir, "..", ".."),
        mustWork = FALSE), "dev", "lassa")
input <- if (length(args) >= 1) args[1] else
    file.path(work_dir, "raw_sequences.fasta")
out_dir <- if (length(args) >= 2) args[2] else work_dir
meta_file <- file.path(dirname(input), "raw_sequences.csv")

min_length <- 100        # shorter sequences cannot hold a primer and amplicon
max_n_fraction <- 0.05   # more N than this: not usable as a template
# Partial sequences bias the set (they cover different regions), so only
# near-complete segments are kept. The NCBI completeness flag is not used: it
# marks most near-full-length sequences as "partial". A sequence must reach
# this fraction of the RefSeq length of its segment (L 7279, S 3402 bases).
min_segment_fraction <- 0.9
ref_length <- c(L = 7279, S = 3402)

read_fasta <- function(file) {
    lines <- readLines(file, warn = FALSE)
    lines <- sub("\r$", "", lines)
    head_idx <- grep("^>", lines)
    if (length(head_idx) == 0) stop("No FASTA records in '", file, "'.")
    ends <- c(head_idx[-1] - 1, length(lines))
    seqs <- mapply(function(s, e) {
        if (e > s) paste(lines[(s + 1):e], collapse = "") else ""
    }, head_idx, ends)
    list(header = sub("^>\\s*", "", lines[head_idx]), seq = unname(seqs))
}

fa <- read_fasta(input)
n_in <- length(fa$header)
# the accession with version is the ID; the rest of the header is a description
id <- sub("\\s.*$", "", fa$header)
id <- sub("\\|.*$", "", id)
description <- trimws(sub("^[^ ]*\\s*\\|?\\s*", "", fa$header))

seq <- toupper(gsub("\\s", "", fa$seq))
seq <- gsub("U", "T", seq, fixed = TRUE)
seq <- gsub("-", "", seq, fixed = TRUE)
non_iupac <- grepl("[^ACGTRYSWKMBDHVN]", seq)
seq <- gsub("[^ACGTRYSWKMBDHVN]", "", seq)
# N at the ends carry no information and would sit in the primer regions
seq <- sub("^N+", "", sub("N+$", "", seq))

len <- nchar(seq)
n_frac <- ifelse(len > 0, vapply(gregexpr("N", seq, fixed = TRUE),
        function(m) sum(m > 0), numeric(1)) / len, 1)
n_ambig <- ifelse(len > 0, vapply(gregexpr("[RYSWKMBDHV]", seq),
        function(m) sum(m > 0), numeric(1)), 0)

# the segment: from the header, else by length (L about 7.3 kb, S about 3.4 kb)
segment <- ifelse(grepl("segment L\\b", description), "L",
    ifelse(grepl("segment S\\b", description), "S", NA_character_))
by_length <- ifelse(len >= 5000, "L", ifelse(len >= 2800 & len <= 4000, "S",
        NA_character_))
segment <- ifelse(is.na(segment), by_length, segment)
fraction <- len / unname(ref_length[segment])

reason <- rep(NA_character_, n_in)
reason[len < min_length] <- sprintf("shorter than %d bases", min_length)
reason[is.na(reason) & (is.na(fraction) | fraction < min_segment_fraction)] <-
    sprintf("partial: under %g%% of the segment length (or no segment)",
        100 * min_segment_fraction)
reason[is.na(reason) & n_frac > max_n_fraction] <-
    sprintf("more than %g%% N", 100 * max_n_fraction)
reason[is.na(reason) & duplicated(id)] <- "duplicate accession"
keep <- is.na(reason)

# ---- orientation and annotation ---------------------------------------------
# Lassa virus is ambisense: each segment has two genes on opposite strands
# (S: GPC and NP, L: Z and the polymerase L). Sequences are deposited in either
# orientation, but primers need templates in one orientation, so the sequences
# are brought to the RefSeq orientation (NC_004296 and NC_004297: GPC and Z on
# the given strand, NP and L on the complementary one). The genes are found as
# open reading frames of the known size, not from the (missing) annotation.
orf_nt <- list(   # length in nt including the stop codon
    S = list(GPC = c(1440, 1600), NP = c(1640, 1800)),
    L = list(Z = c(297, 303), L = c(5500, 7100)))
gene_strand <- list(S = c(GPC = 1, NP = -1), L = c(Z = 1, L = -1))
gene_product <- c(GPC = "glycoprotein precursor", NP = "nucleoprotein",
    Z = "Z protein", L = "RNA polymerase")

revcomp <- function(x) {
    x <- chartr("ACGTRYKMBDHV", "TGCAYRMKVHDB", x)
    vapply(strsplit(x, ""), function(b) paste(rev(b), collapse = ""), "")
}

# ORFs (ATG to stop) of at least min_nt on both strands, positions on the given
# strand (1-based); the first ATG after the previous stop opens the ORF
find_orfs <- function(x, min_nt = 250) {
    n <- nchar(x)
    res <- list()
    for (strand in c(1, -1)) {
        q <- if (strand == 1) x else revcomp(x)
        for (f in 0:2) {
            pos <- seq(f + 1, n - 2, by = 3)
            cod <- substring(q, pos, pos + 2)
            stops <- which(cod %in% c("TAA", "TAG", "TGA"))
            atg <- which(cod == "ATG")
            if (length(stops) == 0 || length(atg) == 0) next
            prev <- c(0, stops[-length(stops)])
            first <- atg[findInterval(prev, atg) + 1]
            ok <- !is.na(first) & first < stops
            a <- pos[first[ok]]
            b <- pos[stops[ok]] + 2
            long <- (b - a + 1) >= min_nt
            if (!any(long)) next
            a <- a[long]
            b <- b[long]
            res[[length(res) + 1]] <- data.frame(strand = strand,
                start = if (strand == 1) a else n - b + 1,
                end = if (strand == 1) b else n - a + 1)
        }
    }
    if (length(res) == 0) {
        return(data.frame(strand = numeric(0), start = numeric(0),
                end = numeric(0)))
    }
    do.call(rbind, res)
}

# the genes of one sequence (a gene truncated at the 5' end starts at the next
# ATG, so the size ranges are wide): a data frame with gene, strand, start, end
find_genes <- function(x, seg) {
    orfs <- find_orfs(x)
    size <- orfs$end - orfs$start + 1
    genes <- lapply(names(orf_nt[[seg]]), function(g) {
        rng <- orf_nt[[seg]][[g]]
        hit <- which(size >= rng[1] & size <= rng[2])
        if (length(hit) == 0) return(NULL)
        # several ORFs of the size of Z occur by chance: Z is the one at the
        # 5' end of the segment, as in the RefSeq (Z starts at about 80)
        if (length(hit) > 1) {
            hit <- hit[order(orfs$start[hit])][1]
        }
        data.frame(gene = g, strand = orfs$strand[hit],
            start = orfs$start[hit], end = orfs$end[hit])
    })
    do.call(rbind, genes)
}

orientation <- rep(NA_character_, n_in)
genes <- vector("list", n_in)
for (i in which(keep)) {
    g <- find_genes(seq[i], segment[i])
    if (is.null(g) || nrow(g) == 0) {
        orientation[i] <- "unknown"
        next
    }
    # Z is short and its ORF is a guess: only the large genes tell the strand
    big <- g[g$gene != "Z", , drop = FALSE]
    expected <- gene_strand[[segment[i]]][big$gene]
    # +1: as the RefSeq, -1: reverse complement of it
    rel <- unique(big$strand * expected)
    if (length(rel) != 1) {
        orientation[i] <- "unknown"
        next
    }
    if (rel == -1) {
        seq[i] <- revcomp(seq[i])
        g <- find_genes(seq[i], segment[i])
        orientation[i] <- "reversed"
    } else {
        orientation[i] <- "as RefSeq"
    }
    genes[[i]] <- g
}

# a sequence whose orientation cannot be told may be reverse complemented: drop
reason[keep & orientation %in% "unknown"] <-
    "orientation unknown (no gene of the segment found as an ORF)"
keep <- is.na(reason)

# identical sequences (after the orientation, so a reverse complement counts)
# would count several times in the coverage: the first one stays
first_of <- match(seq, seq[keep])
copy <- keep & duplicated(ifelse(keep, seq, NA))
copy <- copy & !is.na(first_of)
reason[copy] <- "identical to an earlier template"
same_as <- rep(NA_character_, n_in)
same_as[copy] <- id[keep][first_of[copy]]
keep <- is.na(reason)

# GFF3: the CDS of each template, positions on the template as written
gff <- do.call(rbind, lapply(which(keep), function(i) {
    g <- genes[[i]]
    if (is.null(g) || nrow(g) == 0) return(NULL)
    data.frame(seqid = id[i], source = "prepare_templates", type = "CDS",
        start = g$start, end = g$end, score = ".",
        strand = ifelse(g$strand == 1, "+", "-"), phase = 0,
        attributes = sprintf("ID=%s_%s;Name=%s;product=%s", id[i], g$gene,
            g$gene, gene_product[g$gene]), stringsAsFactors = FALSE)
}))

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

out <- file.path(out_dir, "templates.fasta")
con <- file(out, "w")
writeLines(as.vector(rbind(paste0(">", id[keep]), seq[keep])), con)
close(con)

info <- data.frame(ID = id[keep], Length = len[keep],
    N_fraction = round(n_frac[keep], 4), Ambiguous = n_ambig[keep],
    Description = description[keep], stringsAsFactors = FALSE)
if (file.exists(meta_file)) {
    meta <- read.csv(meta_file, stringsAsFactors = FALSE, check.names = FALSE)
    drop_columns <- c("Organism_Name", "Species", "Genus", "Family", "Length",
        "Molecule_Type", "Submitters")
    meta <- meta[, setdiff(names(meta), drop_columns), drop = FALSE]
    key <- sub("\\.\\d+$", "", info$ID)
    info <- cbind(info, meta[match(key, meta$Accession),
            setdiff(names(meta), "Accession"), drop = FALSE])
    # the segment of the table is often blank or wrong: use the one found above
    info$Segment <- segment[keep]
}
info$Orientation <- orientation[keep]
info$Genes <- vapply(genes[keep], function(g) {
    if (is.null(g)) "" else paste(g$gene, collapse = ",")
}, "")
write.csv(info, file.path(out_dir, "templates_info.csv"), row.names = FALSE)

gff_columns <- c("seqid", "source", "type", "start", "end", "score", "strand",
    "phase", "attributes")
writeLines(c("##gff-version 3",
        do.call(paste, c(gff[, gff_columns], sep = "\t"))),
    file.path(out_dir, "templates_genes.gff3"))

dropped <- data.frame(ID = id[!keep], Length = len[!keep],
    Reason = reason[!keep], Same_as = same_as[!keep],
    stringsAsFactors = FALSE)
write.csv(dropped, file.path(out_dir, "templates_dropped.csv"),
    row.names = FALSE)

cat(sprintf("Read %d sequences from %s\n", n_in, input))
cat(sprintf("Kept %d templates -> %s\n", sum(keep), out))
if (nrow(dropped) > 0) {
    cat("Dropped:\n")
    print(table(dropped$Reason))
}
cat(sprintf("Sequences with characters removed (not IUPAC): %d\n",
        sum(non_iupac)))
cat(sprintf("Templates with ambiguity codes (not N): %d\n",
        sum(n_ambig[keep] > 0)))
cat(sprintf("Templates with N: %d\n", sum(n_frac[keep] > 0)))
if ("Segment" %in% names(info)) {
    cat("Segments:\n")
    print(table(ifelse(is.na(info$Segment) | info$Segment == "", "unknown",
                info$Segment)))
}
cat("Orientation:\n")
print(table(info$Orientation))
cat("Genes found:\n")
print(table(factor(unlist(strsplit(info$Genes, ",")),
            levels = c("GPC", "NP", "Z", "L"))))
cat(sprintf("Length: %d to %d (median %d)\n", min(info$Length),
        max(info$Length), as.integer(median(info$Length))))
