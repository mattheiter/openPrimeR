# Rewrites the bundled data sets and the primer set files as inputs only: no
# results of the evaluation (coverage, thermodynamics, scores) are stored
# (ticket E9-14). Run from the package root with the objects of version 1 in
# tests/testthat/reference/v1_objects (the originals of data/*.rda).
suppressMessages(devtools::load_all(quiet = TRUE))
old <- "tests/testthat/reference/v1_objects"

primer_inputs <- c("Identifier", "ID", "Forward", "Reverse", "primer_length_fw",
    "primer_length_rev", "Direction", "Degeneracy_fw", "Degeneracy_rev", "Run")

strip_primers <- function(primers) {
    primers <- as.data.frame(primers)
    Primers(primers[, primer_inputs])
}

# The published primers of the data sets bind in the first framework region,
# behind the leader. The allowed region of the forward primers is the leader and
# the first framework region (25 codons in the IMGT numbering).
fr1.length <- 75L

strip_templates <- function(templates) {
    templates <- as.data.frame(templates)
    last <- match("Run", names(templates))
    templates <- templates[, seq_len(last)]
    for (suffix in c("", "_ali", "_initial", "_initial_ali")) {
        col <- paste0("Allowed_End_fw", suffix)
        templates[[col]] <- templates[[col]] + fr1.length
    }
    seqs <- templates$Sequence
    templates$Allowed_fw <- substr(seqs, templates$Allowed_Start_fw,
        templates$Allowed_End_fw)
    Templates(templates)
}

# settings: the shipped file with the options of the examples
bundled_settings <- function(mismatches = 5) {
    file <- system.file("extdata", "settings", "C_Taq_PCR_high_stringency.xml",
        package = "openPrimeR")
    settings <- suppressMessages(read_settings(file))
    conOptions(settings)$allowed_mismatches <- mismatches
    settings
}

env <- new.env()
load(file.path(old, "Ippolito.rda"), env)
primer.df <- strip_primers(env$primer.df)
template.df <- strip_templates(env$template.df)
settings <- bundled_settings()
save(primer.df, template.df, settings, file = "data/Ippolito.rda",
    compress = "xz")

env <- new.env()
load(file.path(old, "Tiller.rda"), env)
tiller.primer.df <- strip_primers(env$tiller.primer.df)
tiller.template.df <- strip_templates(env$tiller.template.df)
tiller.settings <- bundled_settings()
save(tiller.primer.df, tiller.template.df, tiller.settings,
    file = "data/Tiller.rda", compress = "xz")

env <- new.env()
load(file.path(old, "Comparison.rda"), env)
primer.data <- lapply(env$primer.data, strip_primers)
template.data <- lapply(env$template.data, strip_templates)
settings <- bundled_settings()
save(primer.data, template.data, settings, file = "data/Comparison.rda",
    compress = "xz")

# the measurements stay, the properties that version 1 computed go
env <- new.env()
load(file.path(old, "RefCoverage.rda"), env)
ref.data <- env$ref.data
primer.data <- lapply(env$primer.data, function(set) {
    list(Primers = strip_primers(set$Primers),
        Templates = strip_templates(set$Templates))
})
save(ref.data, primer.data, file = "data/RefCoverage.rda", compress = "xz")

# the primer set files and the template files of the comparison
base <- file.path("inst", "extdata", "IMGT_data", "comparison")
files <- list.files(base, "csv$", recursive = TRUE, full.names = TRUE)
for (file in files) {
    data <- read.csv(file, check.names = FALSE, stringsAsFactors = FALSE,
        colClasses = c(Forward = "character", Reverse = "character"))
    if (grepl("_templates.csv$", file)) {
        last <- match("Run", names(data))
        data <- data[, seq_len(last)]
    } else {
        data <- data[, intersect(primer_inputs, names(data))]
    }
    write.csv(data, file, row.names = FALSE)
}

# The lists named like the data sets (E11-05) are added by data_set_objects.R.
