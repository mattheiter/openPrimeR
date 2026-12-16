# Partner primers (ticket P04-01): primers that are in the reaction but bind
# outside the templates, such as a reverse primer in the constant region. They
# are flagged in the column `Partner` of a primer table. A partner is not
# evaluated for coverage and is never selected or dropped; it counts for dimers
# and for off-target binding in the templates.

# which primers are flagged as partners (a logical for every row)
is_partner <- function(primers) {
    flag <- if ("Partner" %in% names(primers)) primers[["Partner"]] else NULL
    if (is.null(flag)) {
        return(rep(FALSE, nrow(primers)))
    }
    value <- suppressWarnings(as.logical(flag))
    empty <- is.na(flag) | as.character(flag) == ""
    if (any(is.na(value) & !empty)) {
        stop("The column 'Partner' must hold TRUE or FALSE.", call. = FALSE)
    }
    value %in% TRUE
}

has_partners <- function(primers) {
    any(is_partner(primers))
}

# The primers without the partners, for everything that is about coverage or
# selection; also for a list of primer sets. Anything else is returned as it is.
without_partners <- function(primers) {
    if (is.data.frame(primers)) {
        partner <- is_partner(primers)
        if (!any(partner)) {
            return(primers)
        }
        if (all(partner)) {
            stop_only_partners()
        }
        return(primers[!partner, ])
    }
    if (is.list(primers) && length(primers) > 0 &&
            all(vapply(primers, is.data.frame, logical(1)))) {
        return(lapply(primers, without_partners))
    }
    primers
}

stop_only_partners <- function() {
    stop("All primers are partners: a partner is not evaluated for coverage. ",
        "Add the primers of the set.", call. = FALSE)
}

# The directions that the sequences of the primers have, partners included: what
# the properties of the primers are computed for.
sequence_mode <- function(primers) {
    if (length(primers) == 0) {
        return(NULL)
    }
    if (isTRUE(nrow(primers) == 0)) {
        return("both") # nothing to tell the direction from
    }
    mode <- "both"
    if (all(primers$Forward == "" | is.na(primers$Forward))) {
        mode <- "rev"
    } else if (all(primers$Reverse == "" | is.na(primers$Reverse))) {
        mode <- "fw"
    }
    mode
}

# A primer table of partners as the design and the evaluation take it: one
# sequence per row, the columns of the sequences only and the flag set.
as_partners <- function(partners) {
    if (is.null(partners)) {
        return(NULL)
    }
    if (!is(partners, "Primers")) {
        stop("'partners' must be a 'Primers' object, for example from ",
            "read_primers().", call. = FALSE)
    }
    if (nrow(partners) == 0) {
        return(NULL)
    }
    table <- data.frame(ID = as.character(partners$ID),
        Forward = as.character(partners$Forward),
        Reverse = as.character(partners$Reverse), stringsAsFactors = FALSE)
    fw <- !is.na(table$Forward) & table$Forward != ""
    rev <- !is.na(table$Reverse) & table$Reverse != ""
    if (any(fw == rev)) {
        stop("A partner is one primer: give it a forward or a reverse ",
            "sequence, not both (", paste(table$ID[fw == rev], collapse = ", "),
            ").", call. = FALSE)
    }
    if (anyDuplicated(table$ID)) {
        stop("The partner primers need different names.", call. = FALSE)
    }
    primers <- Primers(complete_primer_table(table))
    primers$Partner <- rep(TRUE, nrow(primers))
    primers
}

# the sequence of each partner (rows of a table of partners)
partner_sequences <- function(primers) {
    fw <- as.character(primers$Forward)
    ifelse(!is.na(fw) & fw != "", fw, as.character(primers$Reverse))
}

# The set and its partners in one table. A column that one of them lacks is NA
# there, and the run is that of the set.
add_partners <- function(set, partners) {
    if (is.null(partners)) {
        return(set)
    }
    if (is.null(set) || nrow(set) == 0) {
        return(partners)
    }
    clash <- intersect(as.character(set$ID), as.character(partners$ID))
    if (length(clash) > 0) {
        stop("A partner has the name of a primer of the set: ",
            paste(clash, collapse = ", "), ".", call. = FALSE)
    }
    set$Partner <- is_partner(set)
    partners$Run <- rep(set$Run[1], nrow(partners))
    my_rbind(set, partners)
}

# The melting temperatures of the primers (the lowest variant of each).
primer_melting <- function(primers, pcr) {
    native_melting_temperatures(partner_sequences(primers), pcr)$lowest
}

# A warning for each partner whose melting temperature does not fit the set:
# further from a primer of the set than the settings allow within a set
# (`melting_temp_diff`). NULL where the settings name no such limit.
partner_melting_note <- function(primers, settings) {
    partner <- is_partner(primers)
    limit <- opti(settings)$melting_temp_diff
    if (is.null(limit)) {
        limit <- constraints(settings)$melting_temp_diff
    }
    if (!any(partner) || all(partner) || is.null(limit) ||
            !"max" %in% names(limit)) {
        return(NULL)
    }
    allowed <- unname(limit["max"])
    melting <- primer_melting(primers, PCR(settings))
    set <- melting[!partner]
    set <- set[!is.na(set)]
    if (length(set) == 0) {
        return(NULL)
    }
    off <- which(partner & (abs(melting - min(set)) > allowed |
                abs(melting - max(set)) > allowed))
    if (length(off) == 0) {
        return(NULL)
    }
    shown <- function(x) format(round(x), trim = TRUE)
    span <- unique(shown(range(set)))
    vapply(off, function(i) {
        paste0(primers$ID[i], " melts at ", shown(melting[i]), " C, the set ",
            "at ", paste(span, collapse = " to "), " C: it may not fit one ",
            "annealing temperature (the settings allow a difference of ",
            allowed, " C).")
    }, character(1))
}

# what every coverage with partners assumes
partner_assumption <- function(ids) {
    if (length(ids) == 0) {
        return(NULL)
    }
    paste0("Coverage assumes that ", length(ids), " partner ",
        if (length(ids) == 1) "primer" else "primers", " (",
        paste(ids, collapse = ", "), ") ",
        if (length(ids) == 1) "binds" else "bind", ".")
}

# The partners of a set as the summary of its evaluation names them: one row per
# partner with its direction, melting temperature and the number of templates
# that it can bind.
partner_table <- function(primers, events, settings) {
    partner <- is_partner(primers)
    if (!any(partner)) {
        return(NULL)
    }
    ids <- as.character(primers$ID)[partner]
    bound <- events[events$primer %in% ids & binds_template(events), ,
        drop = FALSE]
    data.frame(primer = ids,
        direction = as.character(primers$Direction)[partner],
        melting_temp = primer_melting(primers, PCR(settings))[partner],
        templates = vapply(ids, function(id) {
            length(unique(bound$template[bound$primer == id]))
        }, integer(1), USE.NAMES = FALSE), stringsAsFactors = FALSE)
}

# whether the primer of an event binds there well enough to prime: within the
# allowed mismatches, not too weakly, and with a matching 3' end
binds_template <- function(events) {
    rules <- attr(events, "rules")
    margin <- events$annealing_margin
    events$mismatches <= rules$allowed.mismatches &
        (is.na(events$mismatch_3prime) |
                events$mismatch_3prime >= rules$min.mismatch.3prime) &
        !is.na(margin) & margin >= 0
}

# Primer tables that are to be combined get the same columns, NA where a part
# has none: a primer typed in as a table can be added to an evaluated set. A
# table made without a run name takes that of the set, as partners do.
align_primer_parts <- function(parts) {
    partners <- any(vapply(parts, function(x) {
        "Partner" %in% names(x)
    }, logical(1)))
    parts <- lapply(parts, function(x) {
        if (!is.data.frame(x)) {
            return(x)
        }
        flag <- is_partner(x)
        attr(x, "evaluation") <- NULL
        x <- asS3(x)
        if (partners) {
            x$Partner <- flag
        }
        x
    })
    tables <- parts[vapply(parts, is.data.frame, logical(1))]
    # the run of the set: of its own primers, and not the name of a plain table
    own <- Filter(function(x) !all(is_partner(x)), tables)
    named <- Filter(function(x) x$Run[1] != "Primers", own)
    run <- c(named, own, tables)[[1]]$Run[1]
    columns <- unique(unlist(lapply(tables, names)))
    lapply(parts, function(x) {
        if (!is.data.frame(x)) {
            return(x)
        }
        x[setdiff(columns, names(x))] <- rep(list(rep(NA, nrow(x))),
            length(setdiff(columns, names(x))))
        adopts <- partners | x$Run == "Primers"
        x$Run[adopts] <- run
        x[, columns, drop = FALSE]
    })
}

# the primer set, or each of a list of them, with every primer a partner
flag_partners <- function(primers) {
    if (is.data.frame(primers)) {
        primers$Partner <- rep(TRUE, nrow(primers))
        return(primers)
    }
    if (is.list(primers)) {
        return(lapply(primers, flag_partners))
    }
    primers
}

# what the HTML report says about the partners of a set
report_partners_html <- function(primers) {
    partner <- is_partner(primers)
    if (!any(partner)) {
        return("")
    }
    table <- data.frame(ID = as.character(primers$ID),
        Direction = as.character(primers$Direction),
        Sequence = partner_sequences(primers),
        stringsAsFactors = FALSE)[partner, ]
    notes <- partner_assumption(table$ID)
    state <- evaluation_if_possible(primers)
    if (!is.null(state)) {
        notes <- c(notes, partner_lines(state$set))
    }
    notes <- c("Partner primers: in the reaction, but not evaluated for",
        "coverage.", notes)
    report_table(table, paste(html_escape(notes), collapse = " "))
}

# the partners that bind within templates, from the table of partner_table()
partner_binding_note <- function(table) {
    bound <- table[table$templates > 0, , drop = FALSE]
    if (NROW(bound) == 0) {
        return(character(0))
    }
    paste0("partner ", bound$primer, " binds within ", bound$templates,
        " of the templates: it can give products there.")
}
