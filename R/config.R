# Guided setup and the stored user configuration (ticket E5-11).
#
# The configuration is a settings XML file and a small file of options that the
# settings do not hold, in the user's configuration directory. Nothing is
# written without the user's confirmation, loading the package never asks
# anything, and non-interactive sessions never wait for input.

#' The Directory of the Stored Configuration
#'
#' By default \code{tools::R_user_dir("openPrimeR", "config")}. The option
#' \code{openPrimeR.config_dir} overrides it, for example for tests.
#'
#' @return The path of the directory, which may not exist.
#' @keywords internal
config_dir <- function() {
    getOption("openPrimeR.config_dir",
        tools::R_user_dir("openPrimeR", "config"))
}

# paths of the two files of the configuration
config_files <- function() {
    c(settings = file.path(config_dir(), "settings.xml"),
        options = file.path(config_dir(), "options.dcf"))
}

#' Reads the Stored Configuration
#'
#' @return \code{NULL} if there is none, else a list with the \code{settings}
#' (a \code{DesignSettings} object), the \code{options} (a named list: whether
#' binding regions are expressed, the maximal degeneracy, an optional maximal
#' number of primers and the threads) and the \code{path} of the directory.
#' @keywords internal
read_config <- function() {
    files <- config_files()
    if (!file.exists(files[["settings"]])) {
        return(NULL)
    }
    settings <- suppressMessages(suppressWarnings(
        read_settings(files[["settings"]])))
    options <- list(expressed = TRUE, max_degen = 16, max_primers = NA,
        threads = NA)
    if (file.exists(files[["options"]])) {
        stored <- read.dcf(files[["options"]])[1, ]
        options$expressed <- !identical(tolower(stored[["expressed"]]), "no")
        number <- function(name) as_number(stored[[name]])
        options$max_degen <- number("max_degen")
        options$max_primers <- number("max_primers")
        options$threads <- number("threads")
    }
    list(settings = settings, options = options, path = config_dir())
}

#' The Settings a Function Uses
#'
#' The precedence is: settings that the user supplies (an object or a settings
#' file), then the stored configuration, then the settings shipped with the
#' package. Says which of them it used.
#'
#' @param settings A \code{DesignSettings} object, the path of a settings file,
#' or missing or \code{NULL}.
#' @return A list with the \code{settings}, the \code{source} in words, the
#' \code{file} they were read from (\code{NULL} for an object) and the
#' stored \code{options}, \code{NULL} unless the stored configuration was used.
#' @keywords internal
resolve_settings <- function(settings = NULL) {
    if (is(settings, "DesignSettings")) {
        supplied <- "the settings supplied"
        return(list(settings = settings, source = supplied, options = NULL,
                file = NULL))
    }
    if (is.character(settings) && length(settings) == 1) {
        from <- paste("the settings file", settings)
        read <- read_settings(settings)
        return(list(settings = read, source = from, options = NULL,
                file = settings))
    }
    if (!is.null(settings)) {
        stop("Please provide a DesignSettings object or a settings file.")
    }
    stored <- read_config()
    if (!is.null(stored)) {
        from <- paste("the stored configuration in", stored$path)
        found <- list(settings = stored$settings, source = from,
            file = config_files()[["settings"]])
        return(c(found, list(options = stored$options)))
    }
    file <- system.file("extdata", "settings", "A_Taq_PCR_design.xml",
        package = "openPrimeR")
    list(settings = suppressMessages(read_settings(file)),
        source = paste("the shipped settings 'A_Taq_PCR_design.xml'; run",
            "setup_wizard() to store your own"), options = NULL,
        file = file)
}

#' The Settings of a Function with a \code{settings} Argument
#'
#' Every function that takes settings accepts a \code{DesignSettings} object,
#' the path or the name of a settings file (see \code{\link{read_settings}}),
#' or nothing, which is the stored configuration of \code{setup_wizard} or else
#' the settings shipped with the package. A message says which if none were
#' given.
#'
#' @param settings As described.
#' @return A \code{DesignSettings} object.
#' @keywords internal
use_settings <- function(settings = NULL) {
    if (is(settings, "DesignSettings")) {
        return(settings)
    }
    resolved <- resolve_settings(settings)
    if (is.null(settings)) {
        say("Using ", resolved$source, ".")
    }
    resolved$settings
}

# factors from the unit of the question to the unit of the settings (mol/l)
scales <- c(Mg = 1e3, K = 1e3, Na = 1e3, Tris = 1e3, dNTP = 1e3, primer = 1e9)

# the questions of the wizard: key, text, default from the preset, unit factor
# to the unit of the settings (mol/l), and a check of the answer
wizard_questions <- function(settings, preset_name) {
    pcr <- PCR(settings)
    value <- function(name) {
        if (is.null(pcr[[name]])) NA else pcr[[name]]
    }
    list(
        list(key = "preset", text = "Starting preset (A, B or C)",
            default = preset_name, type = "choice", choices = c("A", "B", "C")),
        list(key = "Mg", text = "Magnesium concentration (mM)",
            default = value("Mg_concentration") * 1e3, type = "number"),
        list(key = "K", text = "Potassium concentration (mM)",
            default = value("K_concentration") * 1e3, type = "number"),
        list(key = "Na", text = "Sodium concentration (mM)",
            default = value("Na_concentration") * 1e3, type = "number"),
        list(key = "Tris", text = "Tris concentration (mM)",
            default = value("Tris_concentration") * 1e3, type = "number"),
        list(key = "dNTP", text = "dNTP concentration, all four (mM)",
            default = value("dNTP_concentration") * 1e3, type = "number"),
        list(key = "primer", text = "Primer concentration, total of the mix (nM)",
            default = value("primer_concentration") * 1e9, type = "number"),
        list(key = "mismatches", text = "Allowed mismatches of a binding event",
            default = conOptions(settings)$allowed_mismatches,
            type = "integer", min = 0),
        list(key = "expressed",
            text = "Binding regions are expressed (yes/no)",
            default = "yes", type = "choice", choices = c("yes", "no")),
        list(key = "max_degen", text = "Maximal degeneracy of a primer",
            default = 16, type = "integer"),
        list(key = "max_primers",
            text = paste("Maximal number of primers per direction",
                "(empty for unlimited)"),
            default = NA, type = "integer", unset = "unlimited"),
        list(key = "per_reaction",
            text = per_reaction_question,
            default = design_options(settings)$max.per.reaction,
            type = "integer"),
        list(key = "threads", text = "Threads (empty to choose automatically)",
            default = NA, type = "integer", unset = "automatic"),
        # the one design value that the wizards ask for (ticket E9-19)
        list(key = "amplicon_min", text = "Shortest amplicon (bp)",
            default = design_options(settings)$amplicon[1],
            type = "integer"),
        list(key = "amplicon_max", text = "Longest amplicon (bp)",
            default = design_options(settings)$amplicon[2],
            type = "integer"),
        list(key = "annealing", text = paste("Annealing temperature (C); empty",
            "derives it from the melting temperature range"),
            default = NA, type = "number", unset = "derived",
            intro = paste("With an annealing temperature, binding is judged",
                "at that temperature and the design explores one melting",
                "temperature window (the lowest primer melts 5 C above it),",
                "which is faster. Without one, it is 5 C below the lower end",
                "of the melting temperature range.")))
}

# the value of a reply or NULL if it is not valid for the question
parse_answer <- function(question, reply) {
    if (question$type == "choice") {
        # a unique start of a choice is enough ("y" for "yes")
        hit <- pmatch(toupper(trimws(reply)), toupper(question$choices))
        if (is.na(hit)) {
            return(NULL)
        }
        return(question$choices[hit])
    }
    if (question$type == "text") {
        return(reply)
    }
    number <- as_number(reply)
    lowest <- if (!is.null(question$min)) {
        question$min
    } else if (question$type == "integer") {
        1
    } else {
        0
    }
    if (is.na(number) || number < lowest) {
        return(NULL)
    }
    if (question$type == "integer" && number != round(number)) {
        return(NULL)
    }
    number
}

# one answer: reads the next scripted answer or a line, empty keeps the default;
# an invalid line typed by the user is asked again, an invalid scripted answer
# keeps the default. A required question (the confirmation) has no default for
# the user: an empty line is asked again, so that Enter does not decide
ask_question <- function(question, answers, interactive) {
    default <- question$default
    unset <- if (is.null(question$unset)) "none" else question$unset
    shown <- if (is.na(default)) unset else as.character(default)
    required <- isTRUE(question$required)
    prompt <- if (required) {
        paste0(question$text, ": ")
    } else {
        paste0(question$text, " [", shown, "]: ")
    }
    scripted <- length(answers$queue) > 0
    reply <- ""
    shown_intro <- FALSE
    if (scripted) {
        reply <- answers$queue[[1]]
        answers$queue <- answers$queue[-1]
    }
    repeat {
        if (!scripted && interactive) {
            # readline() cuts a prompt of more than 256 characters, so a long
            # text goes before it
            if (!is.null(question$intro) && !shown_intro) {
                message(question$intro)
                shown_intro <- TRUE
            }
            reply <- readline(prompt)
        }
        reply <- trimws(reply)
        if (reply == "") {
            if (required && !scripted && interactive) {
                message(valid_hint(question))
                next
            }
            return(list(value = default, answers = answers))
        }
        value <- parse_answer(question, reply)
        if (!is.null(value)) {
            return(list(value = value, answers = answers))
        }
        if (scripted || !interactive) {
            message("'", reply, "' is not valid here; keeping ", shown, ".")
            return(list(value = default, answers = answers))
        }
        message("'", reply, "' is not valid here. ", valid_hint(question))
    }
}

# what a question accepts, for the message after an invalid answer
valid_hint <- function(question) {
    switch(question$type,
        choice = paste0("Please enter one of: ",
            paste(question$choices, collapse = ", "), "."),
        integer = paste0("Please enter a whole number of ",
            if (is.null(question$min)) 1 else question$min, " or more."),
        number = "Please enter a number of 0 or more.",
        "Please try again.")
}

#' Guided Setup
#'
#' Walks through the main settings: the starting preset, the PCR conditions,
#' the allowed mismatches, whether binding regions are expressed, the maximal
#' degeneracy, an optional maximal number of primers (which limits the design), the number
#' of primers mixed in one reaction (which only divides a larger set into
#' pools), the threads and the
#' length of the amplicon and, optionally, the annealing temperature (empty:
#' derived from the melting temperature range; given: binding is judged at it
#' and the design explores one melting window). Each
#' question shows its default, which an empty answer keeps. Everything else
#' stays in the settings file. After a summary, the configuration is saved only
#' if the user confirms, as a settings XML file and a file of options in the
#' directory \code{tools::R_user_dir("openPrimeR", "config")}.
#'
#' Functions that take settings, such as \code{design_primers}, use the stored
#' configuration when none is given, and say so. The precedence is: arguments of
#' the call, then settings given by the user, then the stored configuration,
#' then the settings shipped with the package.
#'
#' In a session that is not interactive nothing is asked and nothing is stored,
#' unless \code{answers} is given.
#'
#' @param answers A character vector of answers to the questions in order, then
#' to the confirmation (\code{"y"} to save), for scripts and tests. Empty
#' elements keep the default.
#' @param preset The preset to start from, \code{"A"}, \code{"B"} or
#' \code{"C"}.
#'
#' @return The path of the stored settings file, invisibly, or \code{NULL} if
#' nothing was stored.
#' @seealso \code{\link{show_config}}, \code{\link{reset_config}}
#' @export
#' @examples
#' # scripted answers: the last one declines, so nothing is stored
#' setup_wizard(answers = c(rep("", 15), "no"))
#' \donttest{
#' # asks the questions
#' if (interactive()) setup_wizard()
#' }
setup_wizard <- function(answers = NULL, preset = c("A", "B", "C")) {
    preset <- match.arg(preset)
    interactive <- interactive()
    if (!interactive && is.null(answers)) {
        message("setup_wizard() asks questions and needs an interactive ",
            "session. Nothing was stored.")
        return(invisible(NULL))
    }
    folder <- system.file("extdata", "settings", package = "openPrimeR")
    file <- list.files(folder, pattern = paste0("^", preset, "_.*\\.xml$"),
        full.names = TRUE)
    settings <- suppressMessages(read_settings(file))
    questions <- wizard_questions(settings, preset)
    fields <- c(Mg = "Mg_concentration", K = "K_concentration",
        Na = "Na_concentration", Tris = "Tris_concentration",
        dNTP = "dNTP_concentration", primer = "primer_concentration")
    fields <- fields[fields %in% names(PCR(settings))]
    keys <- vapply(questions, function(q) q$key, character(1))
    questions <- questions[!keys %in% setdiff(names(scales), names(fields))]
    state <- list(queue = as.list(answers))
    given <- list()
    for (question in questions) {
        if (question$key == "preset") {
            next
        }
        reply <- ask_question(question, state, interactive)
        state <- reply$answers
        given[[question$key]] <- reply$value
    }
    for (key in names(fields)) {
        PCR(settings)[[fields[[key]]]] <- given[[key]] / scales[[key]]
    }
    conOptions(settings)$allowed_mismatches <- given$mismatches
    conOptions(settings)$amplicon_min <- given$amplicon_min
    conOptions(settings)$amplicon_max <- given$amplicon_max
    conOptions(settings)$max_primers_per_reaction <- given$per_reaction
    if (!is.na(given$annealing)) {
        PCR(settings)$annealing_temp <- given$annealing
    }
    design_options(settings)  # stops if the two do not fit
    unset <- c(max_primers = "unlimited", threads = "automatic")
    shown <- vapply(names(given), function(key) {
        if (!is.na(given[[key]])) {
            as.character(given[[key]])
        } else if (key %in% names(unset)) {
            unset[[key]]
        } else {
            "none"
        }
    }, character(1))
    lines <- paste(names(given), shown, sep = " = ")
    summary <- c(paste("Preset", preset), lines)
    message("Configuration:\n  ", paste(summary, collapse = "\n  "))
    confirm <- list(key = "confirm", text = "Save this configuration (yes/no)",
        default = "no", type = "choice", choices = c("yes", "no"),
        required = TRUE)
    reply <- ask_question(confirm, state, interactive)
    if (!identical(reply$value, "yes")) {
        message("Nothing was stored.")
        return(invisible(NULL))
    }
    files <- config_files()
    dir.create(dirname(files[["settings"]]), recursive = TRUE,
        showWarnings = FALSE)
    write_settings(settings, files[["settings"]])
    stored <- c(expressed = given$expressed, max_degen = given$max_degen,
        max_primers = ifelse(is.na(given$max_primers), "",
            given$max_primers),
        threads = ifelse(is.na(given$threads), "", given$threads))
    write.dcf(as.data.frame(as.list(stored)), files[["options"]])
    message("Stored in ", dirname(files[["settings"]]), ".\n",
        "Next, run design_wizard() to prepare a primer design with these ",
        "settings.")
    invisible(files[["settings"]])
}

#' Show the Stored Configuration
#'
#' @return The stored configuration, invisibly: a list with the settings,
#' the options and the directory, or \code{NULL} if there is none. The
#' configuration is printed.
#' @seealso \code{\link{setup_wizard}}
#' @export
#' @examples
#' show_config()
show_config <- function() {
    stored <- read_config()
    if (is.null(stored)) {
        message("There is no stored configuration (", config_dir(), "). ",
            "Run setup_wizard() to create one.")
        return(invisible(NULL))
    }
    message("Stored configuration in ", stored$path)
    shown <- function(x) paste(utils::capture.output(print(x)), collapse = "\n")
    message(shown(PCR(stored$settings)))
    message(shown(conOptions(stored$settings)))
    message(shown(unlist(stored$options)))
    invisible(stored)
}

#' Remove the Stored Configuration
#'
#' @param ask Whether to ask for confirmation first, by default in interactive
#' sessions.
#' @param answers An answer to the confirmation for scripts and tests,
#' \code{"y"} to remove.
#'
#' @return \code{TRUE} if the configuration was removed, invisibly.
#' @seealso \code{\link{setup_wizard}}
#' @export
#' @examples
#' # scripted answer: keep the configuration
#' reset_config(answers = "n")
#' \donttest{
#' if (interactive()) reset_config()
#' }
reset_config <- function(ask = interactive(), answers = NULL) {
    files <- config_files()
    present <- files[file.exists(files)]
    if (length(present) == 0) {
        message("There is no stored configuration.")
        return(invisible(FALSE))
    }
    if (ask || !is.null(answers)) {
        prompt <- paste0("Remove the configuration in ", config_dir(),
            " (yes/no)? ")
        reply <- if (is.null(answers)) readline(prompt) else answers[[1]]
        if (!tolower(trimws(reply)) %in% c("y", "yes")) {
            message("Nothing was removed.")
            return(invisible(FALSE))
        }
    }
    unlink(present)
    message("The stored configuration was removed.")
    invisible(TRUE)
}
