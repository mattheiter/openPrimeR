# The bundled data sets hold inputs only. Tests that need results evaluate them.

# A bundled data set as saved by version 1, with its results (E9-14)
v1_data <- function(name) {
    env <- new.env()
    load(test_path("reference", "v1_objects", paste0(name, ".rda")), env)
    env
}

# The templates with the leader as allowed region of the forward primers, as
# for the design of leader primers (the bundled ones add the first framework
# region, 75 nt, for the published primers)
leader_templates <- function(templates) {
    for (suffix in c("", "_ali", "_initial", "_initial_ali")) {
        col <- paste0("Allowed_End_fw", suffix)
        templates[[col]] <- templates[[col]] - 75L
    }
    templates$Allowed_fw <- substr(templates$Sequence,
        templates$Allowed_Start_fw, templates$Allowed_End_fw)
    templates
}

# Primers with their coverage evaluated (all constraints of the settings
# unless given)
evaluated <- function(primers, templates, settings, active = NULL) {
    if (is.null(active)) {
        active <- names(constraints(settings))
    }
    run <- function() {
        check_constraints(primers, templates, settings, active)
    }
    suppressWarnings(suppressMessages(run()))
}

# The primers with the comma-separated site columns of version 1, derived from
# their evaluation, for tests that compare with the text columns.
with_sites <- function(primers) {
    state <- openPrimeR:::evaluation_state(primers)
    events <- openPrimeR:::evaluation(primers)$events
    columns <- openPrimeR:::coverage_column_families(events, primers,
        state$templates)
    for (name in setdiff(colnames(columns), colnames(primers))) {
        primers[[name]] <- columns[[name]]
    }
    primers
}

# The data sets as variables of the caller (the data sets are lists named like
# the set, ticket E11-05); the old objects that data() also creates are not used.
use_ippolito <- function(env = parent.frame()) {
    data <- new.env()
    utils::data("Ippolito", package = "openPrimeR", envir = data)
    assign("primer.df", data$Ippolito$primers, env)
    assign("template.df", data$Ippolito$templates, env)
    assign("settings", data$Ippolito$settings, env)
    invisible(NULL)
}

use_comparison <- function(env = parent.frame()) {
    data <- new.env()
    utils::data("Comparison", package = "openPrimeR", envir = data)
    assign("primer.data", data$Comparison$primers, env)
    assign("template.data", data$Comparison$templates, env)
    assign("settings", data$Comparison$settings, env)
    invisible(NULL)
}
