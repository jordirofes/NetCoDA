test_that("Infomaps Website Works", {
    infomaps_example <- infomaps_website_clustering(graph = filtered_nw,
                                                    rand_seed = 120)

    expect_equal(length(infomaps_example), expected = 6)
    expect_true(all(lengths(infomaps_example) %in%
                 lengths(leiden_clu)))
})
