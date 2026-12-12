# The showcase data as R data sets (ticket E10-15): the template sets of
# inst/extdata/showcase with their binding regions assigned, ready to use with
# design_primers() and check_constraints(). Run from the package root:
#   Rscript data-raw/showcase_datasets.R
# The files stay in inst/extdata, they are what read_templates() is shown on.
suppressMessages(devtools::load_all(quiet = TRUE))

showcase <- function(name) {
    file <- file.path("inst", "extdata", "showcase", name)
    stopifnot(file.exists(file))
    file
}
quiet <- function(x) suppressWarnings(suppressMessages(x))

# genes with a leader that the expression vector replaces: the forward
# primers bind in the leader, which is not expressed (the annotation says so)
leader_set <- function(name) {
    file <- showcase(paste0(name, "_templates.fasta"))
    regions <- regions_from_annotation(
        showcase(paste0(name, "_regions.gff3")), "signal_peptide")
    templates <- quiet(read_templates(file))
    quiet(assign_binding_regions(templates, regions = regions))
}
# coding sequences to express as a whole: the regions are anchored at both ends
anchored_set <- function(name) {
    file <- showcase(paste0(name, "_templates.fasta"))
    quiet(assign_binding_regions(quiet(read_templates(file))))
}

# the names of the data sets are the names of the files
sets <- list(
    Homo_sapiens_TRBV = leader_set("Homo_sapiens_TRBV"),
    Mus_musculus_IGHV = leader_set("Mus_musculus_IGHV"),
    Coxsackievirus_A10_VP1 = anchored_set("Coxsackievirus_A10_VP1"),
    Enterovirus_A71_VP1 = anchored_set("Enterovirus_A71_VP1"),
    HIV1_subtype_B_pol = anchored_set("HIV1_subtype_B_pol")
)
for (name in names(sets)) {
    assign(name, sets[[name]])
    save(list = name, file = file.path("data", paste0(name, ".rda")),
        compress = "xz", compression_level = 9)
}
