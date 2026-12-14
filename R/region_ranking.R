# Ranking of binding regions by what can be covered, without an alignment
# (ticket E6-04).

#' Greedy Cover Size
#'
#' The number of primers that a greedy cover needs for the templates that any
#' primer covers.
#'
#' @param primer Primer index of each binding event.
#' @param template Template index of each binding event.
#' @return A list with the number of covered templates, the number of primers
#' of the greedy cover, the largest number of templates of one primer and
#' \code{cumulative}, the templates covered after each greedy pick.
#' @keywords internal
greedy_cover_size <- function(primer, template) {
    events <- unique(data.frame(primer = primer, template = template))
    if (nrow(events) == 0) {
        empty <- list(covered = 0L, primers = 0L, largest = 0L)
        empty$cumulative <- integer(0)
        return(empty)
    }
    primer.ids <- sort(unique(events$primer))
    template.ids <- sort(unique(events$template))
    template.slot <- match(events$template, template.ids)
    primer.slot <- match(events$primer, primer.ids)
    primer.factor <- factor(primer.slot, levels = seq_along(primer.ids))
    template.factor <- factor(template.slot, levels = seq_along(template.ids))
    by.primer <- split(template.slot, primer.factor)
    by.template <- split(primer.slot, template.factor)
    names(by.primer) <- NULL
    names(by.template) <- NULL
    gain <- lengths(by.primer)
    covered <- rep(FALSE, length(template.ids))
    chosen <- 0L
    cumulative <- integer(0)
    largest <- max(gain)
    while (!all(covered)) {
        best <- which.max(gain)
        chosen <- chosen + 1L
        fresh <- by.primer[[best]][!covered[by.primer[[best]]]]
        covered[fresh] <- TRUE
        cumulative <- c(cumulative, sum(covered))
        for (hit in unlist(by.template[fresh], use.names = FALSE)) {
            gain[hit] <- gain[hit] - 1L
        }
        gain[best] <- -1L
    }
    list(covered = length(template.ids), primers = chosen, largest = largest,
        cumulative = cumulative)
}

#' Suggest Binding Regions
#'
#' Ranks intervals of the allowed binding regions by how many primers it takes
#' to cover the templates, and by the coverage that a set of a given size
#' reaches, without an alignment of the templates.
#'
#' The intervals have the same \code{width}, and their start is an offset from
#' the start of the allowed region of each template, counted on the strand of
#' the primers: offset 0 is the allowed region as given. Offsets run from
#' \code{-extend} up to the end of the region plus \code{extend}, in steps of
#' \code{step}, so that the table also shows what a shift or an extension of
#' the region would change. Only intervals that are within the templates are
#' ranked. Regions are never proposed elsewhere than around the given ones:
#' where primers can bind is decided by the biology, not by this table.
#'
#' For each interval, every distinct window of \code{win.len} bases that
#' starts in it is a candidate primer. A primer covers a template if it binds
#' it with at most \code{mismatches} mismatches, at a site that starts in the
#' interval of that template (the 3' end is not required to match). Every
#' template is covered by a window of its own, so the table ranks by the size
#' of the set: \code{primers} is the size of a greedy cover of the templates
#' that have a candidate in the interval, \code{lower_bound} the smallest set
#' that could cover them if every primer covered as many templates as the best
#' one, and \code{coverage} the share of all templates that the first
#' \code{size} primers of the greedy cover reach.
#'
#' @param template.df A \code{Templates} object with allowed binding regions.
#' @param direction \code{"fw"} or \code{"rev"}.
#' @param win.len The length of the candidate primers.
#' @param width The width of the intervals; the median width of the allowed
#' regions by default.
#' @param mismatches The mismatches up to which a primer covers a template.
#' @param extend How far, in bases, the intervals may lie outside the allowed
#' region on either side.
#' @param step The distance of the starts of successive intervals.
#' @param size The set size at which \code{coverage} is reported.
#' @param max.windows The largest number of distinct windows that are
#' searched. If there are more, the windows are thinned to every few positions.
#' @return A data frame ordered by rank with \code{start} and \code{end}
#' (offsets from the start of the allowed region), \code{covered} (share of
#' templates with a candidate in the interval), \code{primers},
#' \code{lower_bound}, \code{coverage}, \code{windows} (candidates in the
#' interval), \code{current} (the allowed region as given) and \code{rank}.
#' The attribute \code{current} is the row of the region as given.
#' @export
#' @examples
#' data(Ippolito)
#' primer.df <- Ippolito$primers
#' template.df <- Ippolito$templates
#' settings <- Ippolito$settings
#' template.df <- assign_binding_regions(template.df, regions = c(1, 60))
#' suggest_binding_regions(template.df[1:20, ], "fw", win.len = 18,
#'     mismatches = 1, extend = 20, step = 20)
suggest_binding_regions <- function(template.df, direction = c("fw", "rev"),
    win.len = 20, width = NULL, mismatches = 2, extend = 30, step = 10,
    size = 10, max.windows = 2e5) {
    direction <- match.arg(direction)
    if (!methods::is(template.df, "Templates")) {
        stop("Please supply a valid template data frame.")
    }
    if (length(unset_directions(template.df, direction)) != 0) {
        stop("No ", direction_words[[direction]], " binding region is set. ",
            "Set the stretch in which to look for intervals first, for ",
            "example assign_binding_regions(templates, regions = c(1, 100)).",
            call. = FALSE)
    }
    sequences <- toupper(as.character(template.df$Sequence))
    n.bases <- nchar(sequences)
    if (direction == "fw") {
        first <- template.df$Allowed_Start_fw
        last <- template.df$Allowed_End_fw
    } else {
        sequences <- core_reverse_complement(sequences)
        first <- n.bases - template.df$Allowed_End_rev + 1
        last <- n.bases - template.df$Allowed_Start_rev + 1
    }
    first[is.na(first)] <- 1
    last[is.na(last)] <- n.bases[is.na(last)]
    if (is.null(width)) {
        width <- as.integer(stats::median(last - first + 1))
    }
    if (width < win.len) {
        stop("The width of the intervals is smaller than the primer length.")
    }
    region.width <- as.integer(stats::median(last - first + 1))
    offsets <- seq(-extend, max(0, region.width - width) + extend, by = step)
    # candidate windows: starts from the first to the last offset
    last.start <- max(offsets) + width - win.len
    rel <- seq(min(offsets), last.start)
    thin <- max(1L, ceiling(length(rel) * length(sequences) / max.windows))
    rel <- rel[seq(1, length(rel), by = thin)]
    start <- outer(first, rel, "+")
    ok <- start >= 1 & start + win.len - 1 <= n.bases[row(start)]
    windows <- substring(sequences[row(start)[ok]], start[ok],
        start[ok] + win.len - 1)
    windows <- unique(windows[!grepl("[^ACGT]", windows)])
    if (length(windows) == 0) {
        stop("There are no windows inside the templates.")
    }
    sites <- core_binding_sites(windows, sequences, rep(1L, length(sequences)),
        n.bases, "fw", mismatches, "within")$sites
    relative <- sites$start - first[sites$template]
    table <- do.call(rbind, lapply(offsets, function(o) {
        inside <- relative >= o & relative <= o + width - win.len
        found <- greedy_cover_size(sites$primer[inside], sites$template[inside])
        n.windows <- length(unique(sites$primer[inside]))
        reached <- 0L
        if (length(found$cumulative) > 0) {
            reached <- found$cumulative[min(size, length(found$cumulative))]
        }
        data.frame(start = o, end = o + width - 1,
            covered = found$covered / length(sequences),
            primers = found$primers,
            lower_bound = if (found$largest > 0) {
                ceiling(found$covered / found$largest)
            } else {
                0L
            },
            coverage = reached / length(sequences),
            windows = n.windows, current = o == 0)
    }))
    # intervals without a candidate come last
    # the share of templates with a candidate comes first, then the size
    ranking <- order(table$primers == 0, -table$covered, table$primers,
        -table$coverage, table$start)
    table <- table[ranking, ]
    table$rank <- seq_len(nrow(table))
    rownames(table) <- NULL
    attr(table, "current") <- which(table$current)
    table
}
