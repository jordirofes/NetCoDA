test_that("GprofilerAnnotationWorks", {

})

test_that("ModuleAnalysisWorks", {
    set.seed(123)
    random_data <- matrix(sample(fc_data$ExampleFC, size = length(go_fc)*10, replace = TRUE),
                          nrow = length(go_fc), ncol = 10)
    random_z <- colMeans(random_data)/colSds(random_data)
    (sum(random_z > (mean(go_fc)/sd(go_fc)))+1)/(10+1)

    res <- ProteoNet:::.significance_test_z(go_fc, fc_data$ExampleFC, module_length = 4, min_cluster_num = 3, nrep = 10, rand.seed = 123)
    res$p.value
    mean(random_data[,3])/sd(random_data[,3])
    mean(random_z)
    mean(go_fc)


    go_data <- cluster_annotation$gProfiler_res$result[cluster_annotation$gProfiler_res$result$term_id == "GO:0030574",]
    go_unis <- strsplit(cluster_annotation$uni_go_module[cluster_annotation$gProfiler_res$result$term_id == "GO:0030574"], split = "/")[[1]]
    go_fc <- fc_data$ExampleFC[rownames(fc_data) %in% go_unis]


    cluster_annotation$uni_go_module

    mod_res <- module_full_tests(data_fc = fc_data, data_names = rownames(fc_data),
                      annotation_results = cluster_annotation,
                      enrich_method = "gProfiler", min_length = 3, nrep = 10, rand.seed = 123)

})
