test_that("distancePlots Works", {
    set.seed(123)
    test_distance <- calc_fc_distance_plot(object = test_NetCoDAExp,
                        groupVariable = "Groups", contrasts = test_contrasts,
                        random = TRUE, nrep = 10, distribution = FALSE,
                        return_dt = TRUE, distance_score = "fold change",
                        fcCalcFun = "linear model", palette = TRUE,
                        custom_colors = c("black", "green"))

    test_distance <- calc_fc_distance_plot(object = test_NetCoDAExp,
                        groupVariable = "Groups", contrasts = "TestA",
                        random = TRUE, nrep = 10, distribution = FALSE,
                        return_dt = TRUE, distance_score = "fold change",
                        fcCalcFun = "mean", palette = TRUE,
                        custom_colors = c("black", "green"))
    test_distance

    set.seed(123)
    test_distance <- calc_fc_distance_plot(object = test_NetCoDAExp,
                        groupVariable = "Groups", contrasts = "TestA",
                        random = TRUE, nrep = 10, distribution = FALSE,
                        return_dt = TRUE, distance_score = "fold change",
                        fcCalcFun = "linear model")
    test_distance
    expect_equal(nrow(test_distance[[1]]), 154)

    set.seed(123)
    test_distance_corr <- calc_fc_distance_plot(object = test_NetCoDAExp, groupVariable = "Groups",
                                            contrasts = "TestA",
                                            random = TRUE, nrep = 10, distribution = FALSE,
                                            return_dt = TRUE, distance_score = "correlation",
                                            fcCalcFun = "linear model", palette = TRUE, isDataLog2 = TRUE)
    test_distance_corr
    expect_equal(nrow(test_distance_corr[[1]]), 77)
})


test_that("scorePlots Works", {
    test_score <- .mean_distance_score(graph = PPIgraph(test_NetCoDAExp),
                                      communities = PPIcommunities(test_NetCoDAExp),
                                      res_type = "Test")

    test_obs <- distances(PPIgraph(test_NetCoDAExp),
                          PPIcommunities(test_NetCoDAExp)[[1]], PPIcommunities(test_NetCoDAExp)[[1]])
    expect_equal(test_score$ClusterScore[1],
                 mean(test_obs[lower.tri(test_obs)]))
    expect_equal(nrow(test_score), 7)

    set.seed(123)
    test_score_full <- cluster_score(object = test_NetCoDAExp, nrep = 100, test_type = "left-tailed", min_length = 3)
    expect_equal(nrow(test_score_full$Plot_Results$layers[[2]]$data), 100*5)
})
