# 5' tails (ticket P03): a sequence that is ordered at the 5' end of every
# primer of a direction and does not bind the template, such as a sequencing
# adapter.
# It is a setting (`nonbinding_tail_fw`, `nonbinding_tail_rev`). `Forward` and
# `Reverse` of a primer table hold the binding part only; the tail is joined
# where the whole oligo is needed: dimers and hairpins, and the order table.

tail_options <- c(fw = "nonbinding_tail_fw", rev = "nonbinding_tail_rev")

# the longest oligo that thal takes (max_structure_length of the core)
max_oligo_length <- 60L

# the most variants a tail may have: with a primer of 16 variants, the oligo
# stays within the 1,024 variants that the core expands
max_tail_degeneracy <- 64L

# the columns of the sequences of the two directions
direction_columns <- c(fw = "Forward", rev = "Reverse")

no_tails <- c(fw = "", rev = "")

# The tails of the settings in upper case, "" for none.
primer_tails <- function(settings) {
    given <- conOptions(settings)
    vapply(tail_options, function(name) {
        value <- given[[name]]
        if (length(value) == 0 || all(is.na(value))) {
            return("")
        }
        toupper(trimws(as.character(value)))
    }, character(1))
}

has_tails <- function(tails) {
    any(tails != "")
}

# What is wrong with the value of a tail option, or NULL.
tail_problem <- function(name, value) {
    if (length(value) == 0 || (length(value) == 1L && is.na(value))) {
        return(NULL)
    }
    if (length(value) != 1L || !is.character(value) ||
            !grepl("^[ACGTRYSWKMBDHVN]*$", toupper(trimws(value)))) {
        what <- paste("should be one sequence of IUPAC bases (A, C, G, T and",
            "ambiguity codes), 5' to 3' as it is ordered.")
        return(paste0("'", name, "' ", what))
    }
    # an N pairs with nothing and adds no variant; the other codes multiply
    codes <- gsub("N", "", toupper(trimws(value)), fixed = TRUE)
    if (nchar(codes) > 0 && sequence_degeneracy(codes) > max_tail_degeneracy) {
        return(paste0("'", name, "' has more than ", max_tail_degeneracy,
            " variants (ambiguity codes other than N multiply them): dimers ",
            "and hairpins could not be computed. Use N for random bases."))
    }
    NULL
}

# the tails in use as text, for prints and messages
tail_text <- function(tails) {
    used <- tails != ""
    words <- c(fw = "forward ", rev = "reverse ")[names(tails)[used]]
    paste(paste0(words, tails[used]), collapse = ", ")
}

# the sequences of one direction of a primer table, "" where there is none
direction_sequences <- function(primers, direction) {
    sequences <- as.character(primers[[direction_columns[[direction]]]])
    sequences[is.na(sequences)] <- ""
    sequences
}

# Takes the tails of the settings off primers that were entered with them, so
# that the columns hold the binding part. Returns the primers and, for each
# direction, how many primers carried the tail (`stripped`) and how many there
# are (`total`).
strip_tails <- function(primers, tails) {
    stripped <- total <- c(fw = 0L, rev = 0L)
    for (direction in names(tail_options)[tails != ""]) {
        tail <- tails[[direction]]
        column <- direction_columns[[direction]]
        sequences <- direction_sequences(primers, direction)
        total[[direction]] <- sum(sequences != "")
        found <- startsWith(toupper(sequences), tail)
        if (!any(found)) {
            next
        }
        stripped[[direction]] <- sum(found)
        rest <- substring(sequences[found], nchar(tail) + 1L)
        if (any(rest == "")) {
            stop("Primers consist of the ", column, " tail only: ",
                paste(as.character(primers$ID)[found][rest == ""],
                    collapse = ", "), ".", call. = FALSE)
        }
        sequences[found] <- rest
        primers[[column]] <- sequences
        length.column <- paste0("primer_length_", direction)
        if (length.column %in% names(primers)) {
            primers[[length.column]][found] <- nchar(rest)
        }
        degeneracy.column <- paste0("Degeneracy_", direction)
        if (degeneracy.column %in% names(primers)) {
            primers[[degeneracy.column]][found] <- sequence_degeneracies(rest)
        }
    }
    list(primers = primers, stripped = stripped, total = total)
}

# says what strip_tails did
report_stripped <- function(found) {
    for (direction in names(found$stripped)) {
        count <- found$stripped[[direction]]
        total <- found$total[[direction]]
        if (count == 0) {
            next
        }
        what <- paste0(count, " of ", total, " ",
            tolower(direction_columns[[direction]]), " primers carried the ",
            "tail of the settings: it was removed from the binding part.")
        if (count < total) {
            warning(what, " The others are taken as primers without their ",
                "tail: dimers and hairpins include the tail for all.",
                call. = FALSE)
        } else {
            say(what)
        }
    }
    invisible(NULL)
}

# A hint for primers that seem to carry a tail that the settings do not name:
# all primers of a direction are long and start with the same bases.
hint_unset_tail <- function(primers, tails, start = 15L, long = 35L) {
    for (direction in names(tail_options)[tails == ""]) {
        sequences <- toupper(direction_sequences(primers, direction))
        sequences <- sequences[sequences != "" & !is_partner(primers)]
        if (length(sequences) < 2 || any(nchar(sequences) < long) ||
                length(unique(substr(sequences, 1, start))) != 1) {
            next
        }
        warning("All ", tolower(direction_columns[[direction]]), " primers ",
            "are ", long, " bases or longer and start with the same ", start,
            " bases. If that is a 5' tail that does not bind the templates, ",
            "set conOptions(settings)$", tail_options[[direction]], ": it is ",
            "taken as binding part otherwise.", call. = FALSE)
    }
    invisible(NULL)
}

# One oligo per binding part: the tail in front of it. An N of the tail pairs
# with nothing, which the core is told with a '.' (unpaired_symbol). Longer
# oligos than thal takes keep the bases at their 3' end. Empty stays empty.
# The attribute "cut" has the bases left out of each oligo.
join_tail <- function(sequences, tail, for.core = TRUE) {
    cut <- integer(length(sequences))
    if (tail == "") {
        attr(sequences, "cut") <- cut
        return(sequences)
    }
    if (for.core) {
        tail <- chartr("Nn", "..", tail)
    }
    used <- !is.na(sequences) & sequences != ""
    whole <- paste0(tail, sequences[used])
    if (for.core) {
        over <- pmax(nchar(whole) - max_oligo_length, 0L)
        whole <- substring(whole, over + 1L)
        cut[used] <- over
    }
    sequences[used] <- whole
    attr(sequences, "cut") <- cut
    sequences
}

# The primer table with the whole oligos in `Forward` and `Reverse`, as dimers
# and hairpins see them. The attribute "cut" has the bases left out, one per
# oligo that is longer than thal takes.
whole_oligos <- function(primers, settings) {
    tails <- primer_tails(settings)
    cut <- integer(0)
    for (direction in names(tail_options)[tails != ""]) {
        column <- direction_columns[[direction]]
        whole <- join_tail(direction_sequences(primers, direction),
            tails[[direction]])
        cut <- c(cut, attr(whole, "cut"))
        primers[[column]] <- as.vector(whole)
    }
    attr(primers, "cut") <- cut[cut > 0]
    primers
}

# says once how many oligos are too long for thal
report_cut <- function(cut) {
    if (length(cut) > 0) {
        say(length(cut), " oligos with their tail are longer than ",
            max_oligo_length, " bases: dimers and hairpins are computed with ",
            "the ", max_oligo_length, " bases at their 3' end (up to ",
            max(cut), " bases at the 5' end left out).")
    }
    invisible(NULL)
}

# The tails on their own against the limits of the settings: their hairpins,
# their self dimers and the dimer of the two. No choice of primers removes
# these.
tail_findings <- function(tails, settings) {
    if (!has_tails(tails)) {
        return(character(0))
    }
    limit <- function(name) {
        value <- constraints(settings)[[name]]
        if ("min" %in% names(value)) value[["min"]] else NA_real_
    }
    # as the core reads an oligo: an N pairs with nothing
    oligos <- chartr("N", ".", tails[tails != ""])
    oligos <- substring(oligos, pmax(nchar(oligos) - max_oligo_length, 0L) + 1L)
    names(oligos) <- names(tails)[tails != ""]
    pcr <- PCR(settings)
    found <- character(0)
    add <- function(what, energy, cutoff) {
        if (!is.na(cutoff) && !is.na(energy) && energy < cutoff) {
            value <- paste0(round(energy, 1), " kcal/mol, the limit is ",
                cutoff)
            finding <- paste0("The ", what, " (", value,
                "): no choice of primers removes it.")
            found <<- c(found, finding)
        }
    }
    words <- c(fw = "forward tail", rev = "reverse tail")
    for (direction in names(oligos)) {
        oligo <- oligos[[direction]]
        add(paste(words[[direction]], "alone forms a hairpin"),
            rcpp_primer_hairpins(oligo, 310.15, pcr_concentrations(pcr),
                FALSE, core_threads())[[1]], limit("secondary_structure"))
        add(paste(words[[direction]], "alone forms a self dimer"),
            native_dimer_data(oligo, oligo, pcr, TRUE)$DeltaG,
            limit("self_dimerization"))
    }
    if (length(oligos) == 2) {
        add("two tails form a dimer",
            native_dimer_data(oligos[[1]], oligos[[2]], pcr, TRUE)$DeltaG,
            limit("cross_dimerization"))
    }
    found
}

# the oligos of binding parts with one tail each (recycled), as the core reads
# them
oligos_of <- function(sequences, tails) {
    tails <- rep_len(tails, length(sequences))
    result <- as.character(sequences)
    for (tail in unique(tails)) {
        same <- tails == tail
        result[same] <- as.vector(join_tail(sequences[same], tail))
    }
    result
}

# A property of dimers or hairpins (`self_dimer` or `hairpin`) of the tail on
# its own, as the core reads it; NA without a tail.
tail_value <- function(tail, property, pcr) {
    if (tail == "") {
        return(NA_real_)
    }
    oligo <- chartr("N", ".", tail)
    oligo <- substring(oligo, max(nchar(oligo) - max_oligo_length, 0L) + 1L)
    primer_property(oligo, property, pcr)
}

# How much (kcal/mol) a binding part may add to a structure that the tail forms
# by itself before it counts against the primer: any base next to a paired end
# stacks on it, so every primer adds a little.
tail_margin <- 2

# What a structure of each tail may reach without counting against a primer,
# NA without a tail: a limit that is weaker than this is lowered to it.
tail_floor <- function(tails, property, pcr) {
    distinct <- unique(tails)
    values <- vapply(distinct, tail_value, numeric(1), property = property,
        pcr = pcr)
    unname(values)[match(tails, distinct)] - tail_margin
}
