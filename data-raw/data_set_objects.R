# One object per data set, named like the data set (ticket E11-05). The old
# objects (template.df, primer.df, settings, primer.data, ...) stay in the files
# for openPrimeR 2.0.0, because scripts of version 1 use them, and go in a later
# release. Run from the package root after bundled.R:
#   Rscript data-raw/data_set_objects.R
suppressMessages(library(openPrimeR))

add_object <- function(name, build) {
    file <- file.path("data", paste0(name, ".rda"))
    env <- new.env()
    load(file, env)
    env[[name]] <- build(env)
    stopifnot(is.list(env[[name]]), !is.null(names(env[[name]])))
    save(list = ls(env), file = file, envir = env, compress = "xz",
        compression_level = 9)
    cat(name, ":", paste(names(env[[name]]), collapse = ", "), "\n")
}

add_object("Ippolito", function(e) {
    list(primers = e$primer.df, templates = e$template.df,
        settings = e$settings)
})
add_object("Tiller", function(e) {
    list(primers = e$tiller.primer.df, templates = e$tiller.template.df,
        settings = e$tiller.settings)
})
add_object("Comparison", function(e) {
    list(primers = e$primer.data, templates = e$template.data,
        settings = e$settings)
})
add_object("RefCoverage", function(e) {
    list(primers = e$primer.data, results = e$ref.data)
})
