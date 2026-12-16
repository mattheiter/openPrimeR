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
