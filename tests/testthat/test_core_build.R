testthat::local_edition(3)

test_that("the native core is built as C++20 or later", {
    info <- openPrimeR:::core_build_info()
    expect_gte(info$cpp_standard, 202002)
    expect_match(info$compiler, "^(gcc|clang) ")
})
