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
})
