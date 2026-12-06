context("Secondary Structures")

test_that("hairpins are computed natively at the annealing temperature", {
    data(Ippolito)
    sel <- primer.df$Forward == "caggtgcagctgcaggagtcsg"
    PCR(settings)$annealing_temp <- 57
    constraint.df <- check_constraints(primer.df[sel, ], template.df,
        settings, active.constraints = "secondary_structure")
    expect_true(constraint.df[, "Structure_deltaG"] <= 0)
    expect_equal(constraint.df[, "Structure_deltaG_fw"],
        constraint.df[, "Structure_deltaG"], tolerance = 0.01)
    # a reverse primer with considerable structure formation
    primer.df[sel, "Reverse"] <- "cccccccaaaaagggggtttttttttt"
    constraint.df <- check_constraints(primer.df[sel, ], template.df,
        settings, active.constraints = "secondary_structure")
    expect_lt(constraint.df[, "Structure_deltaG"], -2)
    expect_equal(constraint.df[, "Structure_deltaG"],
        constraint.df[, "Structure_deltaG_rev"], tolerance = 0.01)
})
