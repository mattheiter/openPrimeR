context("Dimerization")

dimer_settings <- function(settings) {
    constraints(settings)$self_dimerization <- c(min = -5)
    constraints(settings)$cross_dimerization <- c(min = -5)
    settings
}
# the bundled primers carry computed dimers, which would be reused
without_dimers <- function(primers) {
    primers[, !grepl("Dimer", colnames(primers))]
}

test_that("Self Dimerization", {
    data(Ippolito)
    settings <- dimer_settings(settings)
    sel <- primer.df$Forward == "caggtgcagctgcaggagtcsg"
    constraint.df <- check_constraints(without_dimers(primer.df[sel, ]),
        template.df, settings, active.constraints = "self_dimerization")
    # worst-case binding mode of the ambiguous primer, at 37 C with thal;
    # version 1 had -7.0 at the annealing temperature 57 C
    expect_equal(constraint.df[, "Self_Dimer_DeltaG"], -12.0, tolerance = 0.5)
    # add a reverse primer and check worst-case binding again
    primers <- without_dimers(primer.df[sel, ])
    primers[, "Reverse"] <- "ctcctgcagctgcaggagtcsg"
    constraint.df <- check_constraints(primers, template.df, settings,
        active.constraints = "self_dimerization")
    # 18 pairs of the forward primer with the reverse primer
    expect_equal(constraint.df[, "Self_Dimer_DeltaG"], -21.6, tolerance = 0.5)
    dimers <- evaluation(constraint.df)$dimers
    text <- dimers$structure[dimers$type == "self"]
    structure <- strsplit(text, "\n")[[1]]
    expect_length(structure, 3)
    expect_equal(nchar(gsub("[^|]", "", structure[2])), 18)
})

test_that("a primer without a computable self dimer keeps its row", {
    data(Ippolito)
    settings <- dimer_settings(settings)
    primers <- without_dimers(primer.df[1:4, ])
    primers$Forward[2] <- paste(rep("ACGT", 16), collapse = "")
    expect_warning(constraint.df <- check_constraints(primers, template.df,
        settings, active.constraints = "self_dimerization"),
        "could not be computed")
    expect_equal(nrow(constraint.df), 4)
    expect_true(is.na(constraint.df$Self_Dimer_DeltaG[2]))
    expect_false(anyNA(constraint.df$Self_Dimer_DeltaG[-2]))
})

test_that("Cross Dimerization", {
    data(Ippolito)
    settings <- dimer_settings(settings)
    constraint.df <- check_constraints(without_dimers(primer.df), template.df,
        settings, active.constraints = "cross_dimerization")
    sel <- "gaggtgcagctgktggagwcy"
    test.df <- constraint.df[which(constraint.df$Forward == sel), ]
    expect_equal(test.df[, "Cross_Dimer_DeltaG"], -11.9, tolerance = 0.5)
    prev.G <- test.df[, "Cross_Dimer_DeltaG"]
    # modify cross-dimer partner reverse
    partner <- constraint.df$ID == test.df$Cross_Dimer_Idx1 |
        constraint.df$ID == test.df$Cross_Dimer_Idx2
    constraint.df[which(partner & constraint.df$Forward != sel), "Reverse"] <-
        "cagctgcagctgcaggagtcsg"
    constraint.df <- check_constraints(without_dimers(constraint.df),
        template.df, settings, active.constraints = "cross_dimerization")
    test.df <- constraint.df[which(constraint.df$Forward == sel), ]
    # the energy does not get weaker than it was
    expect_lte(test.df[, "Cross_Dimer_DeltaG"], prev.G + 1e-6)
})

test_that("E10-16: the smallest cross dimer is found for every primer", {
    d <- data.frame(Idx1 = c(1, 1, 2), Idx2 = c(2, 3, 3),
        DeltaG = c(-5, -9, -7))
    expect_equal(openPrimeR:::select_min_cross_idx(d, c("a", "b", "c", "d")),
        c(2L, 3L, 2L, NA))
})
