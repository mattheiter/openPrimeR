# Primer pools (ticket P02-01).

context("Primer pools")

quiet_pools <- function(primers, templates, settings, pools, ...) {
    suppressMessages(suppressWarnings(check_constraints(primers, templates,
                settings, pools = pools, ...)))
}

pool_table <- function(ids, pool) {
    data.frame(pool = pool, primer = ids, stringsAsFactors = FALSE)
}

test_that("one pool with all primers is the full set", {
    use_ippolito()
    primers <- primer.df[1:6, ]
    checked <- quiet_pools(primers, template.df, settings,
        pool_table(primers$ID, "all"), score = TRUE)
    found <- pool_summary(checked)
    covered <- template_coverage(checked)
    expect_identical(found$templates$covered, covered$covered)
    expect_equal(found$coverage, set_summary(checked)$coverage)
    expect_equal(found$pools$score, attr(checked, "score")$score)
})

test_that("pools share primers, and uncovered templates have a reason", {
    use_ippolito()
    primers <- primer.df[1:6, ]
    ids <- as.character(primers$ID)
    pools <- rbind(pool_table(ids[1:4], "A"), pool_table(ids[4:5], "B"))
    checked <- quiet_pools(primers, template.df, settings, pools)
    found <- pool_summary(checked)
    expect_identical(found$pools$primers, c(4L, 2L))
    full <- template_coverage(checked)$covered
    lost <- full & !found$templates$covered
    expect_true(all(found$templates$reason[lost] ==
                "its primers are in no pool"))
    expect_true(all(found$templates$reason[!full] == "no primer covers it"))
    expect_equal(found$score[["mean"]], mean(found$pools$score))
    expect_output(print(found), "2 pools")
    expect_error(pool_summary(primers), "No pools")
    expect_error(quiet_pools(primers, template.df, settings,
            pool_table("nothing", "A")), "not in the set")
})

test_that("a pair divided between two pools amplifies nothing", {
    use_ippolito()
    fw <- primer.df[1:3, ]
    ends <- as.character(template.df$Sequence[1:2])
    ends <- substr(ends, nchar(ends) - 19, nchar(ends))
    rv <- Primers(data.frame(ID = c("r1", "r2"), Forward = "",
            Reverse = openPrimeR:::core_reverse_complement(tolower(ends)),
            stringsAsFactors = FALSE))
    rv$Run <- fw$Run[1]
    both <- rbind(fw, rv)
    ids <- as.character(both$ID)
    apart <- rbind(pool_table(ids[1:3], "fw"), pool_table(ids[4:5], "rev"))
    expect_warning(suppressMessages(check_constraints(both, template.df,
                settings, pools = apart)), "one direction only")
    found <- pool_summary(quiet_pools(both, template.df, settings, apart))
    expect_identical(found$coverage, 0)
    full <- template_coverage(quiet_pools(both, template.df, settings,
            NULL))$covered
    expect_gt(sum(full), 0)
    expect_true(all(found$templates$reason[full] ==
                "its primers are in different pools"))
    together <- pool_summary(quiet_pools(both, template.df, settings,
            pool_table(ids, "all")))
    expect_identical(together$templates$covered, full)
})

test_that("pools can be a list of primer sets with repeated names", {
    use_ippolito()
    one <- primer.df[1:3, ]
    two <- primer.df[c(1, 4), ]
    two$ID[2] <- one$ID[2]
    expect_message(combined <- openPrimeR:::combine_pools(
        list(A = one, B = two)), "Renamed")
    expect_identical(nrow(combined$primers), 4L)
    expect_identical(combined$pools$primer[5],
        paste0(one$ID[2], "_B"))
    found <- pool_summary(quiet_pools(NULL, template.df, settings,
            list(A = one, B = two)))
    expect_identical(found$pools$pool, c("A", "B"))
})

test_that("a pool is judged on the groups that it amplifies most", {
    covered <- cbind(a = c(TRUE, TRUE, FALSE, FALSE, FALSE),
        b = c(TRUE, FALSE, TRUE, FALSE, FALSE))
    own <- openPrimeR:::pool_templates(covered, c("x", "x", "y", "y", "z"))
    expect_identical(unname(own[, "a"]), c(TRUE, TRUE, FALSE, FALSE, TRUE))
    expect_identical(unname(own[, "b"]), c(FALSE, FALSE, TRUE, TRUE, TRUE))
    expect_true(all(openPrimeR:::pool_templates(covered, rep("", 5))))
    behind <- cbind(a = c(TRUE, TRUE, FALSE), b = c(TRUE, FALSE, FALSE),
        c = c(FALSE, FALSE, FALSE))
    own <- openPrimeR:::pool_templates(behind, c("x", "x", "y"))
    expect_identical(unname(own[, "b"]), c(TRUE, TRUE, TRUE))
    # nothing of its own: only the group that no pool amplifies
    expect_identical(unname(own[, "c"]), c(FALSE, FALSE, TRUE))
})

test_that("a group divided between pools is judged on them together", {
    groups <- rep(c("x", "y"), c(4, 2))
    covered <- cbind(a = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
        b = c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE),
        c = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE))
    own <- openPrimeR:::pool_templates(covered, groups)
    expect_identical(unname(own[, "a"]), groups == "x")
    expect_identical(unname(own[, "b"]), groups == "x")
    expect_identical(unname(own[, "c"]), groups == "y")
    judged <- openPrimeR:::judged_coverage(covered, groups)
    expect_identical(unname(judged[1:4, "a"]), rep(TRUE, 4))
    expect_identical(judged[, "c"], covered[, "c"])
    # a pool that the group needs for a single template shares it
    stray <- cbind(a = c(rep(TRUE, 99), FALSE), b = c(rep(FALSE, 99), TRUE))
    expect_identical(openPrimeR:::shared_pools(stray), 1:2)
    # nor do two pools that amplify the same
    expect_identical(openPrimeR:::shared_pools(cbind(stray[, 1], stray[, 1])),
        integer(0))
})

# a set whose units amplify given templates, for the assignment alone
toy_units <- function(units, templates) {
    cover <- matrix(FALSE, length(units), length(templates))
    for (i in seq_along(templates)) {
        cover[templates[[i]], i] <- TRUE
    }
    list(units = units, first = vapply(units, min, numeric(1)),
        second = vapply(units, max, numeric(1)), counts = cover + 0,
        cover = cover, weight = rep(1L, length(templates)),
        pattern = seq_along(templates))
}

test_that("a pool amplifies what its whole units amplify", {
    # one primer alone, and two pairs of a forward and a reverse primer
    found <- toy_units(list(1, c(2, 3), c(2, 4)), list(1, 2, 3, c(1, 3), 2))
    expect_identical(openPrimeR:::pool_cover(found, c(1L, 2L)),
        c(TRUE, FALSE, FALSE, TRUE, FALSE))
    expect_identical(openPrimeR:::pool_cover(found, c(2L, 3L, 4L)),
        c(FALSE, TRUE, TRUE, TRUE, TRUE))
    expect_identical(openPrimeR:::pool_cover(found, integer(0)),
        rep(FALSE, 5))
})

divide <- function(found, capacity, energy, groups = rep("", ncol(found$cover)),
    balance = length(unique(groups)) < 2) {
    blocks <- openPrimeR:::pool_blocks(found, groups, capacity)$blocks
    openPrimeR:::divide_blocks(blocks, capacity, found, energy, -11, balance,
        1L)
}

test_that("pools are balanced and separate strong dimers", {
    found <- toy_units(as.list(1:5), as.list(1:5))
    energy <- matrix(0, 5, 5)
    energy[1, 2] <- energy[2, 1] <- -15
    pools <- divide(found, 3, energy)
    expect_identical(sort(lengths(pools)), c(2L, 3L))
    expect_identical(sort(unlist(pools)), 1:5)
    together <- vapply(pools, function(p) all(1:2 %in% p), logical(1))
    expect_false(any(together))
})

test_that("primers that share templates go into one pool", {
    # primers 1 and 3 amplify the same templates, and so do 2 and 4
    found <- toy_units(as.list(1:4),
        list(c(1, 3), c(1, 3), c(2, 4), c(2, 4), 1, 2, 3, 4))
    pools <- divide(found, 2, matrix(0, 4, 4))
    expect_identical(pools[order(vapply(pools, min, numeric(1)))],
        list(c(1L, 3L), c(2L, 4L)))
})

test_that("pairs stay together, and a primer is copied where needed", {
    # forward primers 1 and 2 both need the reverse primer 3
    found <- toy_units(list(c(1L, 3L), c(2L, 3L)), list(1, 2))
    pools <- divide(found, 2, matrix(0, 3, 3))
    expect_identical(lapply(pools, sort), list(c(1L, 3L), c(2L, 3L)))
})

test_that("groups stay whole and only their primers are placed", {
    # group a needs primers 1 and 2, group b primer 3; 4 adds nothing
    found <- toy_units(as.list(1:4),
        list(c(1, 4), 2, 3))
    blocks <- openPrimeR:::pool_blocks(found, c("a", "a", "b"), 2)
    expect_identical(sort(unlist(blocks$blocks)), 1:3)
    pools <- divide(found, 2, matrix(0, 4, 4), c("a", "a", "b"))
    expect_identical(pools[order(vapply(pools, min, numeric(1)))],
        list(1:2, 3L))
    # a group that needs more than fits is divided
    split <- openPrimeR:::pool_blocks(found, c("a", "a", "b"), 1)
    expect_identical(split$split, "a")
})

test_that("a set is divided within the limit and loses no template", {
    use_ippolito()
    primers <- primer.df
    checked <- quiet_pools(primers, template.df, settings,
        pool_table(as.character(primers$ID), "all"))
    full <- template_coverage(checked)$covered
    run <- function() {
        openPrimeR:::pools_of_set(checked, template.df, settings, 3L)
    }
    set.seed(7)
    before <- stats::runif(1)
    set.seed(7)
    found <- suppressMessages(suppressWarnings(run()))
    expect_identical(stats::runif(1), before)
    expect_true(all(found$pools$primers <= 3))
    expect_identical(found$templates$covered, full)
    expect_identical(suppressMessages(suppressWarnings(run())), found)
    expect_null(openPrimeR:::pools_of_set(checked, template.df, settings, 20L))
})

test_that("a pair of one direction each is divided as a whole", {
    use_ippolito()
    fw <- primer.df[1:6, ]
    ends <- as.character(template.df$Sequence)
    ends <- unique(substr(ends, nchar(ends) - 19, nchar(ends)))[1:3]
    rv <- Primers(data.frame(ID = paste0("r", 1:3), Forward = "",
            Reverse = openPrimeR:::core_reverse_complement(tolower(ends)),
            stringsAsFactors = FALSE))
    rv$Run <- fw$Run[1]
    both <- rbind(fw, rv)
    checked <- quiet_pools(both, template.df, settings,
        pool_table(as.character(both$ID), "all"))
    full <- template_coverage(checked)$covered
    found <- suppressMessages(suppressWarnings(
        openPrimeR:::pools_of_set(checked, template.df, settings, 5L)))
    expect_true(all(found$pools$primers <= 5))
    expect_true(all(found$pools$forward > 0 & found$pools$reverse > 0))
    expect_identical(found$templates$covered, full)
})

test_that("the limit of a reaction is checked and in the shipped settings", {
    use_ippolito()
    xml <- read_settings(example_file("A_Taq_PCR_design.xml"))
    expect_identical(as.numeric(conOptions(xml)$max_primers_per_reaction), 20)
    expect_identical(openPrimeR:::design_options(settings)$max.per.reaction,
        20L)
    conOptions(settings)$max_primers_per_reaction <- 0
    expect_error(openPrimeR:::design_options(settings), "at least 1")
})

# Ippolito primers divided into pools, as a design divides them
divided <- function(env = parent.frame()) {
    use_ippolito(env)
    env$checked <- quiet_pools(env$primer.df, env$template.df, env$settings,
        NULL)
    env$found <- suppressMessages(suppressWarnings(openPrimeR:::pools_of_set(
        env$checked, env$template.df, env$settings, 3L)))
    env$with_pools <- env$checked
    attr(env$with_pools, "pools") <- env$found
}

test_that("the choices are the full set, the pools and a smaller set", {
    divided()
    options <- found$options
    expect_identical(options$option,
        c("Full set", "Pools", "Best smaller set"))
    expect_identical(options$tubes, c(1L, nrow(found$pools), 1L))
    expect_identical(options$primers[3], "3")
    expect_equal(options$coverage[2], options$coverage[1])
    expect_lte(options$coverage[3], options$coverage[1])
    # as the best subset of the package
    best <- openPrimeR:::without_deprecation(
        subset_primer_set(checked, template.df))[[3]]
    expect_equal(options$coverage[3], attr(best, "coverage"))
    expect_identical(pool_summary(with_pools), found)
    expect_error(pool_summary(with_pools[1:2, ]), "No pools")
})

test_that("the order table lists each oligo once and each tube", {
    divided()
    file <- tempfile(fileext = ".csv")
    expect_message(write_primers(with_pools, file, compact = TRUE), "tube")
    table <- utils::read.csv(file)
    expect_identical(nrow(table), nrow(with_pools))
    tubes <- utils::read.csv(sub("\\.csv$", "_tubes.csv", file))
    expect_identical(nrow(tubes), sum(found$pools$primers))
    expect_identical(sort(unique(tubes$Pool)),
        seq_len(nrow(found$pools)))
    write_primers(checked, file, compact = TRUE)
    expect_null(utils::read.csv(file)$Pools)
})

test_that("the report has the sections of the pools only with pools", {
    divided()
    expect_identical(openPrimeR:::report_options_html(checked), "")
    expect_identical(openPrimeR:::report_pool_list_html(checked), "")
    expect_match(openPrimeR:::report_options_html(with_pools),
        "Best smaller set")
    expect_match(openPrimeR:::report_pool_list_html(with_pools), "Pool 1")
    expect_match(openPrimeR:::report_pool_grid_html(with_pools), "IGHV")
    table <- openPrimeR:::view_primers_report(checked, template.df,
        set = with_pools)
    # a primer that no pool needs has none
    expect_identical(sum(table$Pools != ""),
        length(unique(found$primers$primer)))
    expect_null(openPrimeR:::view_primers_report(checked, template.df)$Pools)
})

test_that("a design above the limit has pools and says so in its summary", {
    use_ippolito()
    conOptions(settings)$max_primers_per_reaction <- 3
    result <- suppressMessages(suppressWarnings(
        design_primers(template.df[1:40, ], "fw", settings)))
    expect_gt(nrow(result$opti), 3)
    expect_true(all(result$pools$pools$primers <= 3))
    expect_identical(pool_summary(result), result$pools)
    expect_identical(pool_summary(result$opti), result$pools)
    expect_true(any(grepl("Pools .* of up to 3 primers",
                design_summary(result, quiet = TRUE))))
})

test_that("a given set can be divided as a design divides it", {
    divided()
    conOptions(settings)$max_primers_per_reaction <- 3
    checked <- quiet_pools(primer.df, template.df, settings, "auto")
    expect_identical(pool_summary(checked)$primers, found$primers)
    conOptions(settings)$max_primers_per_reaction <- 20
    expect_message(small <- suppressWarnings(check_constraints(primer.df,
                template.df, settings, pools = "auto")), "not divided")
    expect_error(pool_summary(small), "No pools")
})

test_that("pools can be read from several files", {
    use_ippolito()
    files <- list.files(system.file("extdata", "IMGT_data", "primers", "IGHV",
            package = "openPrimeR"), "vanDongen2003_[ABC]", full.names = TRUE)
    pools <- lapply(files, function(file) {
        suppressMessages(suppressWarnings(read_primers(file)))
    })
    names(pools) <- c("A", "B", "C")
    checked <- quiet_pools(NULL, template.df, settings, pools)
    found <- pool_summary(checked)
    expect_identical(found$pools$primers,
        unname(vapply(pools, nrow, integer(1))))
    # the files name different primers alike
    expect_identical(nrow(checked), sum(vapply(pools, nrow, integer(1))))
    expect_false(anyDuplicated(as.character(checked$ID)) > 0)
})

# twelve single primers, each a block, and some dimers
toy_instance <- function(seed = 3) {
    set.seed(seed)
    found <- toy_units(as.list(1:12), lapply(1:30, function(i) sample(12, 3)))
    energy <- matrix(0, 12, 12)
    energy[upper.tri(energy)] <- sample(c(0, -5, -12), 66, replace = TRUE,
        prob = c(0.6, 0.3, 0.1))
    list(found = found, energy = energy + t(energy), blocks = as.list(1:12))
}

test_that("the core counts the costs of pools as the reference does", {
    toy <- toy_instance()
    for (seed in 1:5) {
        set.seed(seed)
        at <- sample(3, 12, replace = TRUE)
        pools <- openPrimeR:::pool_primers(toy$blocks, at, 3L)
        expect_equal(
            openPrimeR:::rcpp_pool_costs(toy$blocks,
                as.integer(toy$found$first), as.integer(toy$found$second),
                toy$found$cover, as.numeric(toy$found$weight), toy$energy, -11,
                at, 3L),
            ref_pool_cost(pools, toy$found, toy$energy, -11))
    }
})

test_that("the core divides as well as the reference in pools and primers", {
    for (seed in 1:3) {
        toy <- toy_instance(seed)
        mine <- openPrimeR:::divide_blocks(toy$blocks, 5L, toy$found,
            toy$energy, -11, TRUE, 1L)
        reference <- ref_divide_blocks(toy$blocks, 5L, toy$found, toy$energy,
            -11, TRUE, 1L)
        expect_true(all(lengths(mine) <= 5))
        expect_identical(sort(unique(unlist(mine))), 1:12)
        # the dimers and templates in several pools are searched, not exact
        cost <- function(pools) {
            ref_pool_cost(pools, toy$found, toy$energy, -11)
        }
        expect_equal(cost(mine)[1:2], cost(reference)[1:2])
    }
})

test_that("a division that is out of time keeps its best pools and says so", {
    toy <- toy_instance()
    expect_warning(
        pools <- openPrimeR:::divide_blocks(toy$blocks, 5L, toy$found,
            toy$energy, -11, TRUE, 1L, timeout = 0),
        "stopped at the timeout")
    expect_true(all(lengths(pools) <= 5))
    expect_identical(sort(unique(unlist(pools))), 1:12)
})
