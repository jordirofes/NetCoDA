test_that("Cluster Enrichment Works", {
    expect_equal(nrow(enrichResults(test_proteoNetExp)), 160)
})
