# The Lassa virus showcase data set (ticket P01-03): the S and L segments as
# templates for the design of primers that detect any of them. Run from the
# package root after the scripts of data-raw/lassa:
#   Rscript data-raw/lassa/prepare_templates.R     (needs raw_sequences.fasta
#       and raw_sequences.csv from NCBI Virus in dev/lassa, see below)
#   Rscript data-raw/lassa/suggest_regions.R
#   Rscript data-raw/lassa/prepare_binding_regions.R
#   Rscript data-raw/Lassa_virus.R
# It writes the data set data/Lassa_virus.rda and the file
# Lassa_virus_genes.gff3 in the folder inst/extdata/showcase.
#
# Raw data: all Lassa virus sequences of NCBI Virus (NCBI Nucleotide, taxon
# Mammarenavirus lassaense), 2,877 records, the file dated 2026-12-12. Only
# near-complete segments are kept (at least 90% of the RefSeq length of S, 3402
# nt, or L, 7279 nt; the completeness flag of NCBI is not used), brought to one
# orientation, with one sequence per template and without identical sequences
# (prepare_templates.R lists every sequence left out and why). The binding
# regions are one 200-base window per direction and segment, chosen by
# suggest_binding_regions() in the genes GPC and NP (S) and L (L).
suppressMessages(devtools::load_all(quiet = TRUE))
work <- file.path("dev", "lassa")
quiet <- function(x) suppressWarnings(suppressMessages(x))

templates <- quiet(read_templates(file.path(work, "templates.fasta")))
regions <- read.csv(file.path(work, "regions_table.csv"),
    stringsAsFactors = FALSE)
info <- read.csv(file.path(work, "templates_info.csv"),
    stringsAsFactors = FALSE)
key <- sub("^>", "", templates$ID)
templates <- templates[key %in% regions$template, ]
key <- sub("^>", "", templates$ID)
# not expressed: the target is the RNA to detect, not a protein to express
# nolint next: object_name_linter
Lassa_virus <- quiet(assign_binding_regions(templates, regions = regions,
        expressed.fw = FALSE, expressed.rev = FALSE))
# the segment is the group of a template, for the coverage by group
# nolint next: object_name_linter
Lassa_virus$Group <- info$Segment[match(key, info$ID)]
stopifnot(!anyNA(Lassa_virus$Group), validObject(Lassa_virus))
save(Lassa_virus, file = file.path("data", "Lassa_virus.rda"),
    compress = "xz", compression_level = 9)

# the genes of the templates (CDS of GPC, NP, Z and L as open reading frames),
# for the interpretation of the regions; not binding regions
gff <- readLines(file.path(work, "templates_genes.gff3"))
keep <- c(TRUE, sub("\t.*", "", gff[-1]) %in% key)
writeLines(gff[keep], file.path("inst", "extdata", "showcase",
        "Lassa_virus_genes.gff3"))
