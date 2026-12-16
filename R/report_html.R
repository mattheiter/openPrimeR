# Building blocks of the HTML report (ticket E10-19): tables as HTML and the
# key numbers at the top. The templates are in inst/extdata/report.

# A table as HTML with the caption below it. Cells are escaped unless the
# caller has made them HTML (escape = FALSE), as the table of primers does.
report_table <- function(table, caption = NULL, escape = TRUE, class = NULL) {
    if (is.null(table) || nrow(table) == 0) {
        return("")
    }
    table <- as.data.frame(table, stringsAsFactors = FALSE)
    if (escape) {
        table[] <- lapply(table, function(x) html_escape(format(x)))
        colnames(table) <- html_escape(colnames(table))
    }
    attr <- if (is.null(class)) "" else sprintf("class=\"%s\"", class)
    html <- knitr::kable(table, format = "html", row.names = FALSE,
        escape = FALSE, table.attr = attr)
    html <- as.character(html)
    note <- if (!is.null(caption)) {
        sprintf("<p class=\"caption\">%s</p>", caption)
    }
    paste0("<div class=\"table-wrap\">", html, "</div>", note, "\n")
}

# The templates that the set covers but binds less than strongly, lowest first
# (at most `shown` rows), with the share of the site that is bound.
report_medium_html <- function(primers, shown = 50) {
    ev <- evaluation_if_possible(primers)
    if (is.null(ev)) {
        return("")
    }
    table <- ev$templates
    table <- table[table$binding %in% c("medium", "weak"), , drop = FALSE]
    if (nrow(table) == 0) {
        return("")
    }
    table <- table[order(table$bound), , drop = FALSE]
    total <- nrow(table)
    table <- utils::head(table, shown)
    out <- data.frame(Template = table$template, Group = table$group,
        Bound = paste0(floor(100 * table$bound), "%"),
        stringsAsFactors = FALSE)
    names(out)[3] <- "Share bound"
    if (all(is.na(out$Group))) {
        out$Group <- NULL
    }
    caption <- sprintf(paste0("%d covered templates are bound less than 90%% ",
        "at the annealing temperature of %s &deg;C (medium binding).%s"),
        total, format(round(gate_temperature(ev$settings))),
        if (total > shown) {
            paste0(" The ", shown, " lowest are listed; template_coverage() ",
                "has all of them.")
        } else {
            ""
        })
    report_table(out, caption)
}

# The key numbers of an evaluated set: a list of label and number pairs.
report_facts <- function(primers, templates) {
    ev <- evaluation_if_possible(primers)
    facts <- list(primers = nrow(primers), templates = nrow(templates))
    groups <- unique(as.character(templates$Group))
    facts$groups <- length(groups[!is.na(groups) & groups != ""])
    if (!is.null(ev)) {
        facts$amplified <- round(ev$set$coverage * ev$set$templates)
        facts$failed <- failed_primer_count(ev$constraints)
    }
    facts$direction <- get_analysis_mode(primers)
    facts
}

# the boxes at the top of the report
report_facts_html <- function(facts) {
    box <- function(number, label) {
        sprintf("<div class=\"fact\"><span class=\"number\">%s</span>%s</div>",
            number, html_escape(label))
    }
    kinds <- c(fw = "forward", rev = "reverse", both = "forward and reverse")
    kind <- paste(kinds[[facts$direction]], "primers")
    templates <- if (facts$groups > 1) {
        paste0("templates in ", facts$groups, " groups")
    } else {
        "templates"
    }
    boxes <- c(box(facts$primers, kind), box(facts$templates, templates))
    if (!is.null(facts$amplified)) {
        share <- round(100 * facts$amplified / facts$templates)
        label <- sprintf("templates amplified (%d of %d)", facts$amplified,
            facts$templates)
        passing <- paste0(facts$primers - facts$failed, " of ", facts$primers)
        boxes <- c(boxes, box(paste0(share, "%"), label),
            box(passing, "primers meet all constraints"))
    }
    paste0("<div class=\"facts\">", paste(boxes, collapse = ""), "</div>\n")
}

# Draws a plot in the report; a plot that could not be made (NULL, with a
# message) leaves no trace instead of the text NULL.
report_show_plot <- function(plot) {
    if (inherits(plot, "ggplot")) {
        print(plot)
    }
    invisible(NULL)
}

# What a report says on the 5' tails: which they are, what counts them and how
# long the products are with and without them. "" without tails.
report_tails_html <- function(primers, settings) {
    tails <- primer_tails(settings)
    if (!has_tails(tails)) {
        return("")
    }
    mode <- sequence_mode(primers)
    ends <- if (mode == "both") c("fw", "rev") else mode
    added <- sum(nchar(tails[ends]))
    lengths <- if (mode == "both" && !is.null(evaluation_state(primers))) {
        template_coverage(primers)$amplicon_length
    }
    lengths <- lengths[!is.na(lengths)]
    products <- if (length(lengths) > 0) {
        paste0("Products of ", range_text(lengths), " bp without the tails ",
            "are ", range_text(lengths + added), " bp with them.")
    } else {
        paste0("The tails add ", added, " bp to every product.")
    }
    names.of <- c(fw = "forward", rev = "reverse")[names(tails)[tails != ""]]
    paste0("<p><b>5' tails</b> (not binding the templates): ",
        paste0(names.of, " <code>", tails[tails != ""], "</code>",
            collapse = ", "),
        ". Self dimers, cross dimers and hairpins are those of the whole ",
        "oligos; all else is that of the binding parts. ", products, "</p>\n")
}

# The sections of a report on a set with pools (P02); "" without pools.
report_pools_of <- function(primers) {
    current_pools(primers)
}

# the choices: one tube with the full set, the pools, or a smaller set
report_options_html <- function(primers) {
    pools <- report_pools_of(primers)
    if (is.null(pools)) {
        return("")
    }
    options <- pools$options
    table <- data.frame(Option = options$option, Tubes = options$tubes,
        "Primers per tube" = options$primers,
        "Templates amplified" = paste0(round(100 * options$coverage, 1), "%"),
        "Worst cross dimer (kcal/mol)" = round(options$worst_dimer, 1),
        Score = options$score, check.names = FALSE)
    several <- sum(pools$templates$n_pools > 1)
    paste0("<h1>Options</h1>\n", report_table(table, paste0(
        "A reaction holds at most ", pools$limit, " primers here. The pools ",
        "hold ", sum(pools$pools$primers), " primers in all, the full set ",
        nrow(primers), "; ", several, " templates are amplified in several ",
        "pools. The score of the pools is the mean and the range.")))
}

# how many templates of each group each pool amplifies, if there are groups
report_pool_grid_html <- function(primers) {
    pools <- report_pools_of(primers)
    if (is.null(pools)) {
        return("")
    }
    templates <- pools$templates
    groups <- sort(unique(templates$group))
    if (length(groups) < 2) {
        return("")
    }
    in.pool <- lapply(strsplit(templates$pools, ", ", fixed = TRUE),
        function(x) pools$pools$pool %in% x)
    in.pool <- do.call(rbind, in.pool)
    cells <- lapply(seq_along(pools$pools$pool), function(i) {
        vapply(groups, function(g) {
            sum(in.pool[templates$group == g, i])
        }, integer(1))
    })
    names(cells) <- paste("Pool", pools$pools$pool)
    table <- data.frame(Group = groups,
        Templates = as.integer(table(factor(templates$group, groups))),
        cells, check.names = FALSE, row.names = NULL)
    report_table(table, "Templates of each group that each pool amplifies.")
}

# one row per pool, then the primers of each
report_pool_list_html <- function(primers) {
    pools <- report_pools_of(primers)
    if (is.null(pools)) {
        return("")
    }
    x <- pools$pools
    span <- function(low, high, digits) {
        ifelse(is.na(low), "", paste(round(low, digits), "to",
            round(high, digits)))
    }
    table <- data.frame(Pool = x$pool, Primers = x$primers,
        Forward = x$forward, Reverse = x$reverse, Templates = x$templates,
        Groups = x$groups,
        "Melting temperature (C)" = span(x$melting_low, x$melting_high, 1),
        "Worst cross dimer (kcal/mol)" = round(x$worst_dimer, 1),
        Score = round(x$score, 1), check.names = FALSE)
    if (!is.null(x$amplicon_low)) {
        table[["Amplicons (bp)"]] <- span(x$amplicon_low, x$amplicon_high, 0)
    }
    if (all(table$Groups == "")) {
        table$Groups <- NULL
    }
    members <- pools$primers
    at <- match(members$primer, as.character(primers$ID))
    sequence <- function(column) as.character(primers[[column]])[at]
    lists <- vapply(x$pool, function(pool) {
        rows <- which(members$pool == pool)
        list <- data.frame(ID = members$primer[rows],
            Forward = sequence("Forward")[rows],
            Reverse = sequence("Reverse")[rows])
        list <- list[, vapply(list, function(v) any(v != ""), logical(1)),
            drop = FALSE]
        paste0("<h2>Pool ", html_escape(pool), "</h2>\n", report_table(list))
    }, character(1))
    paste0("<h1>Pools</h1>\n", report_table(table, paste(
        "Each pool is one reaction. Dimers, amplification and the score are",
        "those of the primers of the pool.")), paste(lists, collapse = ""))
}
