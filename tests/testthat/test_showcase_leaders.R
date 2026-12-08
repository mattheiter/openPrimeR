context("Showcase leader templates")

showcase <- function(name) {
    system.file("extdata", "showcase", name, package = "openPrimeR")
}

test_that("the leader files locate the leaders in the templates", {
    sets <- c(Homo_sapiens_TRAV = 45, Homo_sapiens_TRBV = 73,
        Mus_musculus_IGHV = 115)
    for (name in names(sets)) {
        templates <- showcase(paste0(name, "_templates.fasta"))
        leaders <- showcase(paste0(name, "_leader.fasta"))
        expect_true(nzchar(templates), info = name)
        seqs <- Biostrings::readDNAStringSet(templates)
        expect_length(seqs, sets[[name]])
        expect_true(all(substr(as.character(seqs), 1, 3) == "ATG"),
            info = name)
        expect_false(any(duplicated(as.character(seqs))), info = name)
        found <- suppressWarnings(suppressMessages(read_templates(templates)))
        found <- suppressMessages(
            assign_binding_regions(found, leaders, NULL, expressed.fw = FALSE)
        )
        expect_equal(nrow(found), sets[[name]])
        expect_true(all(found$Allowed_Start_fw == 1L), info = name)
        # the allowed region is the leader of the same template
        wanted <- Biostrings::width(Biostrings::readDNAStringSet(leaders))
        expect_equal(as.integer(found$Allowed_End_fw), as.integer(wanted),
            info = name)
        expect_true(all(found$Allowed_End_fw >= 30), info = name)
        expect_true(all(found$Allowed_End_fw < found$Sequence_Length),
            info = name)
        expect_true(all(!found$Expressed_fw), info = name)
    }
})
