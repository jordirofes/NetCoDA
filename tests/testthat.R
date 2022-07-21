library(testthat)
library(ProteoNet)
library(matrixStats)
library(gprofiler2)
library(clusterProfiler)
library(ggplot2)

cluster_annotation <- readRDS(paste0(path.package("ProteoNet"), "/extdata/cluster_annotation.rds"))
fc_data <- read.csv(paste0(path.package("ProteoNet"), "/extdata/fc_data_example.csv"), header = TRUE, row.names = 1)
test_check("ProteoNet")

# cluster_annotations <- readRDS("D:/TesisMiriam/SarsCoVPPIanalysis/string700_website_results/gProfilerAnnotation/annotated_clusters.rds")
# cluster_annotation_88 <- cluster_annotations
# cluster_annotation_88$cluster_communities <- cluster_annotations$cluster_communities["88"]
# cluster_annotation_88$gProfiler_res <- gprofiler_results
# cluster_annotation_88$uni_go_module <- cluster_annotations$uni_go_module[cluster_annotations$gProfiler_res$result$query == "88"]
# cluster_annotation_88$geneSets <- cluster_annotation_88$geneSets[cluster_annotation_88$gProfiler_res$term_id]
# saveRDS(cluster_annotation_88, "./inst/extdata/cluster_annotation.rds")
