test_that("GO Simplification works", {
    test_1 <- c("GO:0000375","GO:0000377", "GO:0000398","GO:0008380", "GO:0006397","GO:0016071", "GO:0006396", "GO:0000245")

    test_2 <- c("GO:0042773","GO:0042775","GO:0006119","GO:0022904","GO:0009060",
        "GO:0022900","GO:0045333","GO:0015980","GO:0019646","GO:0009206",
        "GO:0006754","GO:0009145","GO:0009201","GO:0009142","GO:0006091",
        "GO:0015986","GO:0042776","GO:0009205","GO:0009141","GO:0009199",
        "GO:0046034","GO:0009144","GO:0006164","GO:0009152","GO:0009165",
        "GO:0072522","GO:0046390","GO:0009260","GO:1901293")
    test_1_simp <- ProteoNet:::simplify_go_vector(test_1, ontology = "bp",
                                                  go_type = "in",
                                                  go_network = go_network)
    test_2_amp <- ProteoNet:::simplify_go_vector(test_2, ontology = "bp",
                                                 go_type = "out")
    expect_equal(test_1_simp, "GO:0000245")
    expect_equal(test_2_amp, c("GO:0006091","GO:0009141","GO:0046034",
                               "GO:0046390","GO:0072522","GO:1901293"))

})
