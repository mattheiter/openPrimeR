# A wizard that prepares one design run (ticket E7-13): templates, directions,
# binding regions, expression, constraints, mismatches and degeneracy. It shows
# what the choices mean before the run, and writes the settings, the prepared
# templates and the R code that repeats the run. Base R only.

# a question of the wizard
# how the two limits on the number of primers differ, asked by both wizards
per_reaction_question <- paste("Primers mixed in one reaction at most (a",
    "larger set is also divided into pools; the maximal number above limits",
    "the design and costs coverage)")

make_question <- function(key, text, default = NA, type = "text",
    choices = NULL, required = FALSE, intro = NULL, unset = NULL,
    min = NULL) {
    list(key = key, text = text, default = default, type = type,
        choices = choices, required = required, intro = intro, unset = unset,
        min = min)
}

# the questions of one direction's binding region
region_questions <- function(direction, has_region) {
    name <- if (direction == "fw") "forward" else "reverse"
    key <- function(prefix) paste0(prefix, "_", direction)
    modes <- c("keep", "gene", "interval", "motif", "leader", "suggest")
    gene_text <- if (direction == "fw") {
        "start at the first base of the template"
    } else {
        "end at the last base of the template"
    }
    mode_text <- paste("Binding region of the", name, "primers")
    mode_intro <- paste0(
        "Binding region of the ", name, " primers:\n",
        "  keep: the regions already in the templates\n",
        "  gene: the whole template is expressed, the primers ", gene_text,
        "\n",
        "  interval: first and last position, the same for all templates\n",
        "  motif: a primer or IUPAC sequence located in each template\n",
        "  leader: a FASTA file with the regions\n",
        "  suggest: the best intervals, ranked by achievable coverage")
    motif_text <- paste("Motif or primer (IUPAC) that locates the", name,
        "region")
    default <- if (has_region) "keep" else "gene"
    first <- paste("First position of the", name, "region")
    last <- paste("Last position of the", name, "region")
    leader <- paste("FASTA file with the", name, "regions")
    again <- "Mismatches allowed when locating it"
    mode <- make_question(key("region"), mode_text, default, "choice", modes,
        intro = mode_intro)
    list(mode = mode,
        start = make_question(key("start"), first, 1, "integer"),
        end = make_question(key("end"), last, 100, "integer"),
        motif = make_question(key("motif"), motif_text),
        mismatches = make_question(key("motif_mismatches"), again, 2,
            "integer", min = 0),
        leader = make_question(key("leader"), leader))
}

# the region of the suggestion of the given rank, as an interval of positions
suggested_interval <- function(templates, direction, suggestion, rank) {
    row <- suggestion[suggestion$rank == rank, , drop = FALSE]
    if (nrow(row) == 0) {
        stop("There is no suggestion with rank ", rank, ": the table has ",
            nrow(suggestion), " rows.", call. = FALSE)
    }
    width <- nchar(as.character(templates$Sequence))
    if (direction == "fw") {
        from <- stats::median(templates$Allowed_Start_fw, na.rm = TRUE)
    } else {
        from <- stats::median(width - templates$Allowed_End_rev + 1,
            na.rm = TRUE)
    }
    c(max(1, round(from + row$start)), round(from + row$end))
}

# the suggestion of a direction: shows the best intervals and takes one
wizard_suggestion <- function(templates, direction, has, ask) {
    current <- templates
    if (!has) {
        current <- assign_binding_regions(templates, regions = c(1, 100))
    }
    table <- suggest_binding_regions(current, direction)
    message("Suggested intervals for the ", direction, " primers:")
    message(paste(utils::capture.output(
        print(utils::head(table, 5), row.names = FALSE)), collapse = "\n"))
    rank <- ask(make_question(paste0("rank_", direction),
            "Use the suggestion with this rank", 1, "integer"))
    suggested_interval(current, direction, table, rank)
}

# one direction's region from the answers
wizard_region <- function(templates, direction, ask, ask_file = ask) {
    has <- length(unset_directions(templates, direction)) == 0
    questions <- region_questions(direction, has)
    mode <- ask(questions$mode)
    if (mode == "keep" && !has) {
        message("The templates have no ", direction, " binding region; ",
            "taking the whole template as expressed.")
        mode <- "gene"
    }
    region <- list(mode = mode, value = NULL)
    if (mode == "interval") {
        first <- ask(questions$start)
        last <- ask(questions$end)
        region$value <- c(first, max(first, last))
    } else if (mode == "motif") {
        region$value <- ask(questions$motif)
        if (is.na(region$value) || !nzchar(region$value)) {
            stop("No motif was given for the ", direction, " binding region.",
                call. = FALSE)
        }
        region$mismatches <- ask(questions$mismatches)
    } else if (mode == "leader") {
        region$value <- ask_file(questions$leader)
        if (is.na(region$value) || !nzchar(region$value)) {
            stop("No leader file was given for the ", direction,
                " binding region.", call. = FALSE)
        }
    } else if (mode == "suggest") {
        region$value <- wizard_suggestion(templates, direction, has, ask)
    }
    region
}

# the argument of assign_binding_regions for a region
region_anchor <- function(templates, region, direction) {
    if (is.null(region) || region$mode %in% c("keep", "gene")) {
        return(NULL)
    }
    if (region$mode == "motif") {
        return(locate_anchor(templates, region$value, direction,
                mismatches = region$mismatches))
    }
    region$value
}

# the templates with the regions of the answers
wizard_apply_regions <- function(templates, regions, expressed) {
    first <- region_anchor(templates, regions$fw, "fw")
    second <- region_anchor(templates, regions$rev, "rev")
    # one direction per call: the modes of the directions can differ
    if (!is.null(first)) {
        templates <- without_deprecation(
            assign_binding_regions(templates, fw = first))
    }
    if (!is.null(second)) {
        templates <- without_deprecation(
            assign_binding_regions(templates, rev = second))
    }
    modes <- vapply(regions, function(region) region$mode, character(1))
    flag <- function(direction) {
        chosen <- direction %in% names(modes) && modes[[direction]] != "gene"
        if (chosen) expressed else NULL
    }
    templates <- set_coding_columns(templates, flag("fw"), flag("rev"), NULL,
        NULL)
    gene <- names(modes)[modes == "gene"]
    if (length(gene) > 0) {
        templates <- anchor_regions(templates, gene)
    }
    templates
}

# the R code that runs the design
wizard_script <- function(files, call_args, when) {
    c(paste("# Written by design_wizard() on", when),
        "library(openPrimeR)",
        sprintf("settings <- read_settings(%s)", deparse1(files[["settings"]])),
        sprintf("templates <- readRDS(%s)", deparse1(files[["templates"]])),
        if ("partners" %in% names(files)) {
            sprintf("partners <- readRDS(%s)", deparse1(files[["partners"]]))
        },
        sprintf("result <- design_primers(templates, %s)", call_args),
        "design_summary(result)",
        "# Next: an HTML report of this design (needs Pandoc and rmarkdown)",
        "# create_report(result, \"report.html\")")
}

#' Wizard to Prepare a Design
#'
#' Walks through what a design run needs: the templates, the directions, the
#' binding regions (kept, the ends of a fully expressed template, an interval,
#' a motif or primer to locate, a file of leader regions, or a suggestion),
#' whether the regions are expressed, the
#' allowed mismatches, the maximal degeneracy, an optional maximal number of
#' primers, the required coverage in percent and, for both directions, the
#' length of the amplicon. For one direction, it also asks for a FASTA file
#' with partner primers, such as the reverse primer in a constant region (see
#' the argument \code{partners} of \code{\link{design_primers}}); an empty
#' answer means none. Each question shows its default, which an empty
#' answer keeps; the defaults come from the stored configuration (see
#' \code{\link{setup_wizard}}) or the shipped settings. Before anything is
#' written, the regions are validated and a design with greedy selection only
#' estimates the set size, the lower bound and the coverage. The wizard does not
#' run the full design: the script it writes does.
#'
#' The result is a folder with the settings (\code{settings.xml}), the prepared
#' templates (\code{templates.rds}) and an R script (\code{design.R}) that
#' runs the design without the wizard.
#'
#' In a session that is not interactive nothing is asked and nothing is
#' written, unless \code{answers} is given.
#'
#' @param templates A \code{Templates} object or the path of a FASTA file. If
#' missing, the first question asks for a file.
#' @param answers A character vector of answers in the order of the questions,
#' for scripts and tests. Empty elements keep the default.
#' @param output The folder for the files.
#' @param estimate Whether to estimate the design before writing (for up to
#' 2,000 templates).
#'
#' @return A list with the prepared \code{templates}, the \code{settings}, the
#' \code{call} (the arguments of \code{design_primers}), the \code{files}
#' written, and the \code{estimate}, invisibly; \code{NULL} if nothing was
#' written.
#' @seealso \code{\link{setup_wizard}}, \code{\link{design_primers}},
#' \code{\link{suggest_binding_regions}}
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' # scripted answers (direction, binding regions, expressed, mismatches,
#' # degeneracy, primers, primers per reaction, coverage, partner primers,
#' # tail, folder, confirmation);
#' # "no" writes nothing
#' answers <- c("fw", "keep", "yes", "", "", "", "", "", "",
#'     tempfile("wizard"), "no")
#' design_wizard(template.df[1:20, ], answers = answers, estimate = FALSE)
#' \donttest{
#' if (interactive()) design_wizard(template.df)
#' }
design_wizard <- function(templates = NULL, answers = NULL, output = NULL,
    estimate = TRUE) {
    interactive <- interactive()
    if (!interactive && is.null(answers)) {
        message("design_wizard() asks questions and needs an interactive ",
            "session. Nothing was written.")
        return(invisible(NULL))
    }
    wiz <- new.env()
    wiz$state <- list(queue = as.list(answers))
    ask <- function(question) {
        reply <- ask_question(question, wiz$state, interactive)
        wiz$state <- reply$answers
        reply$value
    }
    # a file that must exist: a typed name is asked again until it does; a
    # scripted answer cannot be asked again and gives NA. An optional file may
    # be left empty (NA); a scripted name of a missing file then stops.
    ask_file <- function(question, optional = FALSE) {
        repeat {
            scripted <- length(wiz$state$queue) > 0
            path <- ask(question)
            if (!is.na(path) && file.exists(path)) {
                return(path)
            }
            if (optional && is.na(path)) {
                return(path)
            }
            if (optional && (scripted || !interactive)) {
                stop("There is no such file: '", path, "'.")
            }
            if (scripted || !interactive) {
                return(NA_character_)
            }
            problem <- if (is.na(path)) {
                "Please enter a file name."
            } else {
                paste0("There is no such file: '", path, "'.")
            }
            message(problem, " Please try again.")
        }
    }
    resolved <- resolve_settings(NULL)
    settings <- resolved$settings
    stored <- resolved$options
    message(wizard_settings_text(resolved))
    if (is.null(templates)) {
        path <- ask_file(list(key = "templates",
                text = "FASTA file with the templates", default = NA,
                type = "text"))
        if (is.na(path)) {
            message("There is no such file. Nothing was written.")
            return(invisible(NULL))
        }
        templates <- path
    }
    if (is.character(templates)) {
        templates <- suppressWarnings(suppressMessages(
            read_templates(templates)))
    }
    if (!is(templates, "Templates")) {
        stop("Please supply a Templates object or a FASTA file.")
    }
    lengths <- nchar(as.character(templates$Sequence))
    message(nrow(templates), " templates, ", min(lengths), " to ",
        max(lengths), " nt.")
    direction <- ask(make_question("direction", "Directions", "both",
            "choice", c("both", "fw", "rev")))
    wanted <- if (direction == "both") c("fw", "rev") else direction
    regions <- list()
    for (d in wanted) {
        regions[[d]] <- wizard_region(templates, d, ask, ask_file)
    }
    was_expressed <- is.null(stored) || isTRUE(stored$expressed)
    expressed <- TRUE
    # with the mode gene the region is expressed by definition
    if (any(vapply(regions, function(x) x$mode != "gene", logical(1)))) {
        expressed <- ask(make_question("expressed",
                "Binding regions are expressed (yes/no)",
                if (was_expressed) "yes" else "no", "choice",
                c("yes", "no"))) == "yes"
    }
    mismatches <- ask(make_question("mismatches",
            "Allowed mismatches of a binding event",
            conOptions(settings)$allowed_mismatches, "integer", min = 0))
    degen <- if (is.null(stored)) 16 else stored$max_degen
    max_degen <- ask(make_question("max_degen", "Maximal degeneracy", degen,
            "integer"))
    most <- if (is.null(stored)) NA else stored$max_primers
    max_primers <- ask(make_question("max_primers",
            "Maximal number of primers per direction (empty for unlimited)",
            most, "integer", unset = "unlimited"))
    most_mixed <- design_options(settings)$max.per.reaction
    per_reaction <- ask(make_question("per_reaction", per_reaction_question,
            most_mixed, "integer"))
    if (per_reaction != most_mixed) {
        conOptions(settings)$max_primers_per_reaction <- per_reaction
    }
    required_text <- paste("Share of the templates the primers must cover",
        "(percent, 100 = all)")
    percent <- ask(make_question("required", required_text, 100, "number"))
    if (percent > 100) {
        message("The share is at most 100 percent (all templates); using 100.")
        percent <- 100
    }
    required <- percent / 100
    conOptions(settings)$allowed_mismatches <- mismatches
    if (direction == "both") {
        # the one design value that the wizard asks for (ticket E9-19)
        have <- design_options(settings)$amplicon
        shortest <- ask(make_question("amplicon_min",
                "Shortest amplicon (bp)", have[1], "integer"))
        longest <- ask(make_question("amplicon_max",
                "Longest amplicon (bp)", have[2], "integer"))
        conOptions(settings)$amplicon_min <- shortest
        conOptions(settings)$amplicon_max <- longest
        design_options(settings)  # stops if the two do not fit
    }
    prepared <- wizard_apply_regions(templates, regions, expressed)
    for (d in wanted) {
        message(wizard_validation(prepared, d))
    }
    # the other primer of the reaction, if only one direction is designed
    partners <- NULL
    if (direction != "both") {
        other <- if (direction == "fw") "reverse" else "forward"
        path <- ask_file(list(key = "partners",
                text = paste0("FASTA file with partner primers, such as the ",
                    other, " primer in the constant region (empty for none)"),
                default = NA, type = "text", unset = "none"),
            optional = TRUE)
        if (!is.na(path)) {
            partners <- as_partners(read_primers(path, partner = TRUE,
                direction = if (direction == "fw") "rev" else "fw"))
        }
    }
    # 5' tails of the primers that the reaction has
    for (d in c("fw", "rev")) {
        if (!(d %in% wanted || !is.null(partners))) {
            next
        }
        name <- tail_options[[d]]
        have <- primer_tails(settings)[[d]]
        word <- if (d == "fw") "forward" else "reverse"
        tail <- ask(make_question(name,
                paste0("5' tail of the ", word, " primers, a sequence that ",
                    "does not bind the templates, such as a sequencing ",
                    "adapter (none for no tail)"),
                if (have == "") NA else have, "text", unset = "none"))
        if (is.na(tail) || tolower(trimws(tail)) == "none") {
            tail <- ""
        }
        if (!is.null(tail_problem(name, tail))) {
            message(tail_problem(name, tail), " Keeping ",
                if (have == "") "no tail" else have, ".")
            tail <- have
        }
        if (tail != "" || have != "") {
            conOptions(settings)[[name]] <- toupper(trimws(tail))
        }
    }
    most_primers <- if (is.na(max_primers)) 0 else max_primers
    call_args <- paste0("\"", direction, "\", settings, required.cvg = ",
        required, ", max.degen = ", max_degen, ", max.primers = ",
        most_primers, if (!is.null(partners)) ", partners = partners")
    result <- NULL
    if (estimate && nrow(prepared) <= 2000) {
        result <- wizard_estimate(prepared, direction, settings, required,
            max_degen, most_primers, partners)
        message(wizard_estimate_text(result, wanted, nrow(prepared)))
    }
    where <- if (is.null(output)) file.path(getwd(), "openPrimeR_design") else
        output
    folder <- ask(make_question("output", "Folder for the files", where))
    confirm <- ask(make_question("confirm", "Write the files (yes/no)", "no",
            "choice", c("yes", "no"), required = TRUE))
    if (!identical(confirm, "yes")) {
        message("Nothing was written.")
        return(invisible(NULL))
    }
    files <- wizard_write(folder, settings, prepared, call_args, partners)
    message("Written to ", folder, "; run source(", deparse1(files[["script"]]),
        ") to run the design.")
    invisible(list(templates = prepared, settings = settings,
            call = call_args, files = files, estimate = result))
}

# what the validation of the regions of a direction says
wizard_validation <- function(templates, direction) {
    checked <- suppressWarnings(validate_binding_regions(templates, direction))
    counts <- table(checked$status)
    named <- paste(names(counts), counts, sep = " = ", collapse = ", ")
    paste0(direction, " regions: ", named, "; median length ",
        stats::median(checked$length, na.rm = TRUE), " nt.")
}

# a design with greedy selection only; NULL if nothing could be designed
wizard_estimate <- function(templates, direction, settings, required,
    max_degen, max_primers, partners = NULL) {
    options <- design_options(settings)
    options$local.iterations <- 0L
    guess <- function() {
        design_primers_native(whole_regions(templates), direction, settings, required, 300,
            max_degen, NULL, "wizard", max_primers, options = options,
            partners = partners)
    }
    tryCatch(suppressWarnings(suppressMessages(guess())),
        error = function(e) NULL)
}

wizard_estimate_text <- function(result, directions, n) {
    if (is.null(result)) {
        return("The estimate found no primers with these settings.")
    }
    one <- function(d) {
        r <- result$report[[d]]
        paste0(d, ": ", r$size, " primers, at least ", r$lower_bound,
            " needed, ", r$coverable, " of ", n, " templates can be covered")
    }
    paste0("Estimate (greedy selection): ",
        paste(vapply(directions, one, character(1)), collapse = "; "), ".")
}

# which settings the wizard loads: the file, where it comes from, how to change
wizard_settings_text <- function(resolved) {
    from <- if (is.null(resolved$options)) {
        "no stored configuration; the settings shipped with the package"
    } else {
        "stored by setup_wizard()"
    }
    pcr <- PCR(resolved$settings)
    chemistry <- paste0("Mg ", signif(pcr[["Mg_concentration"]] * 1e3, 3),
        " mM, Na ", signif(pcr[["Na_concentration"]] * 1e3, 3), " mM, ",
        "primers ", signif(pcr[["primer_concentration"]] * 1e9, 3), " nM")
    paste0("Settings loaded from ", resolved$file, "\n  (", from, "; ",
        chemistry, ")\n  To change the PCR conditions, run setup_wizard() ",
        "first.")
}

# the files of the run
wizard_write <- function(folder, settings, templates, call_args,
    partners = NULL) {
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    files <- c(settings = file.path(folder, "settings.xml"),
        templates = file.path(folder, "templates.rds"),
        script = file.path(folder, "design.R"))
    write_settings(settings, files[["settings"]])
    saveRDS(templates, files[["templates"]])
    if (!is.null(partners)) {
        files[["partners"]] <- file.path(folder, "partners.rds")
        saveRDS(partners, files[["partners"]])
    }
    code <- wizard_script(files, call_args, format(Sys.time(), "%Y-%m-%d"))
    writeLines(code, files[["script"]])
    files
}
