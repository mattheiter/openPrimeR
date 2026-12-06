# The store of primer properties (ticket E5-01).

context("Property store")

pcr <- list(Na_concentration = 0, Mg_concentration = 0.0015,
    K_concentration = 0.05, Tris_concentration = 0,
    dNTP_concentration = 8e-4, primer_concentration = 2e-7,
    template_concentration = 1.28e-11)
primers <- c("CAGGTGCAGCTGGTGGAGTC", "GGGGGCCCCCAAAAATTTTT",
    "CAGGTGCAGCTGGTGGAGTC", "ATATATATATGCGCGCGCAC", "acaggtgcccactcccaggtgcag")

test_that("values agree with the native computations", {
    store <- openPrimeR:::property_store(primers)
    value <- function(name, ...) {
        openPrimeR:::store_values(store, name, pcr, ...)
    }
    strings <- openPrimeR:::core_string_properties(primers)
    expect_equal(value("length"), strings$length)
    expect_equal(value("gc_ratio"), strings$gc_ratio)
    expect_equal(value("runs"), strings$runs)
    melting <- openPrimeR:::native_melting_temperatures(primers, pcr)
    expect_equal(value("melting_lowest"), melting$lowest)
    expect_equal(value("melting_highest"), melting$highest)
    hairpin <- openPrimeR:::native_hairpins(primers, 37, pcr)$deltaG
    expect_equal(value("hairpin", 37), hairpin)
    dimer <- openPrimeR:::native_dimer_data(primers, primers, pcr, TRUE)$DeltaG
    expect_equal(value("self_dimer", 37), dimer)
})

test_that("a value is computed once across calls", {
    store <- openPrimeR:::property_store(primers)
    computations <- function(name) {
        openPrimeR:::store_info(store)$computations[[name]]
    }
    first <- openPrimeR:::store_values(store, "melting_lowest", pcr,
        rows = c(1, 2))
    expect_equal(computations("melting_lowest"), 2)
    # whoever asks later, for the same conditions, gets the stored values
    again <- openPrimeR:::store_values(store, "melting_lowest", pcr)
    expect_equal(again[1:2], first)
    expect_equal(computations("melting_lowest"), 4)
    openPrimeR:::store_values(store, "melting_lowest", pcr)
    openPrimeR:::store_values(store, "melting_highest", pcr, rows = 5)
    expect_equal(computations("melting_lowest"), 4)
    # other conditions are other values
    other <- pcr
    other$Mg_concentration <- 0.003
    openPrimeR:::store_values(store, "melting_lowest", other)
    expect_equal(computations("melting_lowest"), 8)
    info <- openPrimeR:::store_info(store)
    expect_equal(info$rows, 5)
    expect_equal(info$distinct, 4)
    expect_equal(nrow(info$columns), 2 + 2)
})

test_that("bad input is reported", {
    store <- openPrimeR:::property_store(primers)
    expect_error(openPrimeR:::store_values(store, "nothing", pcr),
        "unknown property")
    expect_error(openPrimeR:::store_values(store, "length", pcr, rows = 99),
        "does not exist")
    expect_error(openPrimeR:::property_store(c("CAGT", NA)), "NA")
    bad <- openPrimeR:::property_store(c("CAGT", "CAGXTG"))
    expect_error(openPrimeR:::store_values(bad, "length", pcr), "CAGXTG|IUPAC")
    # too long for the model: no value
    long <- openPrimeR:::property_store(strrep("A", 70))
    expect_true(is.na(openPrimeR:::store_values(long, "hairpin", pcr)))
})

test_that("the store of the session is shared", {
    openPrimeR:::reset_session_store()
    computations <- function(name) {
        openPrimeR:::store_info(
            openPrimeR:::session_store())$computations[[name]]
    }
    first <- openPrimeR:::primer_property(primers[1:2], "melting_lowest", pcr)
    expect_equal(computations("melting_lowest"), 2)
    # evaluation, filtering and scoring ask in their own ways
    second <- openPrimeR:::primer_property(rev(primers), "melting_lowest", pcr)
    expect_equal(computations("melting_lowest"), 4)
    expect_equal(second[c(5, 4)], first)
    openPrimeR:::primer_property(c(NA, ""), "length", pcr)
    expect_equal(computations("length"), 1)
    openPrimeR:::reset_session_store()
    expect_equal(computations("melting_lowest"), 0)
})
