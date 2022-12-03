library(limma)
library(AnnotationDbi)
library(igraph)
library(testthat)
library(ProteoNet)
library(matrixStats)
library(gprofiler2)
library(clusterProfiler)
library(ggplot2)
library(openxlsx)
library(reticulate)
library(SummarizedExperiment)
prot_data <- read.csv(paste0(path.package("ProteoNet"), "/extdata/prot_data_example.csv"), header = TRUE, row.names = 1)
# test_check("ProteoNet")

ppi_db <- read.csv(paste0(path.package("ProteoNet"), "/extdata/ppi_db_example.csv"), header = TRUE, row.names = 1)
test_pheno <- read.csv(paste0(path.package("ProteoNet"), "/extdata/phenodata_example.csv"),
                       header = TRUE, row.names = 1)

test_proteoNetExp <- createProteoNetExp(assayData = prot_data, phenoData = test_pheno)
test_proteoNetExp <- setPPIdb(test_proteoNetExp, PPIgraph = ppi_db,
                              databaseInfo = "TestDB", keepUnmatched = TRUE)
test_proteoNetExp <- setClustering(test_proteoNetExp,
                                   clusterFun = "Leiden", resolution_parameter = 0.05)
test_proteoNetExp <- enrichPPIclusters(test_proteoNetExp, enrichFun = "gProfiler2",
                                       organismDB = "hsapiens")
test_proteoNetExp <- modulePPIanalysis(test_proteoNetExp, groupVariable = "Groups", test = "binomial",
                                       contrasts = c("TestB - TestA", "TestC - TestA"))

set.seed(123)
leiden_clu <- igraph::cluster_leiden(filtered_nw, resolution_parameter = 0.05)
plot(leiden_clu, filtered_nw)
hist(sapply(communities(leiden_clu), length))

annotated_clusters <- annotate_gProfiler(cluster_communities = communities(leiden_clu),
                                         universe = unlist(communities(leiden_clu)),
                                         organism = "hsapiens", ont = "bp")
annotated_clusters2 <- annotate_clusterProfiler(cluster_communities = leiden_clu[1],
                                         universe = unlist(leiden_clu),
                                         organismDB = org.Hs.eg.db, ont = "bp")


leiden_clu <- read.csv(paste0(path.package("ProteoNet"), "/extdata/leiden_cluster_example.csv"), sep = " ", header = TRUE, row.names = 1)
clu_names <- unique(leiden_clu$uni_clu_dict)

leiden_clu <- lapply(clu_names, function(clu){
    return(rownames(leiden_clu)[leiden_clu$uni_clu_dict %in% clu])
})
names(leiden_clu) <- clu_names
annotated_clusters <- annotate_gProfiler(cluster_communities = leiden_clu,
                                         universe = unlist(leiden_clu),
                                         organism = "hsapiens", ont = "bp")

module_results <- module_full_tests(data_fc = fc_data, data_names = rownames(fc_data),
                                    annotation_results = annotated_clusters,
                                    enrich_method = "gProfiler", p.adjust.method = "fdr", min_length = 3,
                                    rand.seed = 123, nrep = 100, module_test = "z.resampling")
summarized_results <- lapply(module_results, summarize_go_module_analysis,
                             sig_test_threshold = 1/3)

go_network <- makeGOGraph("bp")
go_network <- graph_from_graphnel(go_network)
# module_results_b <- module_full_tests(data_fc = fc_data, data_names = rownames(fc_data),
#                                     annotation_results = annotated_clusters,
#                                     enrich_method = "gProfiler", p.adjust.method = "fdr", min_length = 3,
#                                     rand.seed = 123, nrep = 19999, module_test = "binomial")
#
# univariate_results <- readRDS("./Sars_CoV_full_model_lima.rds")
# univariate_results <- lapply(names(module_results), function(x){
#     univariate_dt <- univariate_results[[x]]
#     univariate_dt[rownames(univariate_dt) %in% unique(unlist(prot_found)),]
# })
# names(univariate_results) <- names(module_results)

# dir.create("./string700_results/Test/Test_that")
# results_plot(module_analysis_results = module_results, univariate_results = univariate_results,
#              simplify_go = TRUE, ontology = "BP", univariate_comp = TRUE,
#              output_dir = "./string700_results/Test/Test_that/", sig_test_threshold = 0,
#              compare_contrasts = TRUE, compare_contrasts_list = list(names(module_results)))





