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
library(VennDiagram)
library(ggpubr)
library(cowplot)
library(qpdf)
library(RColorBrewer)

prot_data <- read.csv(paste0(path.package("ProteoNet"), "/extdata/prot_data_example.csv"), header = TRUE, row.names = 1)
# prot_data[paste0("TestD", 1:3)] <- prot_data[paste0("TestA", 1:3)] + matrix(rnorm(n = 143*3, mean = 0, sd = 0.05), nrow = 143, ncol = 3)

# test_check("ProteoNet")
test_contrasts <- c("TestB - TestA", "TestC - TestA")

ppi_db <- read.csv(paste0(path.package("ProteoNet"), "/extdata/ppi_db_example.csv"), header = TRUE, row.names = 1)
test_pheno <- read.csv(paste0(path.package("ProteoNet"), "/extdata/phenodata_example.csv"),
                       header = TRUE, row.names = 1)
# test_pheno <- rbind(test_pheno, data.frame(Samples = paste0("TestD", 1:3), Groups = rep("TestD", 3)))

test_proteoNetExp <- createProteoNetExp(assayData = prot_data, phenoData = test_pheno)
test_proteoNetExp <- setPPIdb(test_proteoNetExp, PPIgraph = ppi_db,
                              databaseInfo = "TestDB", keepUnmatched = TRUE)

test_proteoNetExp <- setClustering(test_proteoNetExp,
                                   clusterFun = "Leiden", resolution_parameter = 0.05)

test_proteoNetExp <- enrichPPIclusters(test_proteoNetExp, enrichFun = "gProfiler2",
                                       organismDB = "hsapiens", pAdjustMethod = "g_SCS")

test_proteoNetExp <- modulePPIanalysis(test_proteoNetExp, groupVariable = "Groups", test = "binomial",
                                       contrasts = test_contrasts, fcCalcFun = "linear model")

test_mod_mat <- model.matrix(~ Groups + 0, test_pheno)
colnames(test_mod_mat) <- unique(test_pheno$Groups)

test_fit <- lmFit(prot_data, design = test_mod_mat)
test_fit <- contrasts.fit(test_fit, contrasts = makeContrasts(contrasts = test_contrasts, levels = test_mod_mat))
test_fit <- eBayes(test_fit)
test_results <- lapply(seq_along(test_contrasts),function(x){topTable(fit = test_fit, coef = x,number = Inf, sort.by = "none")})

export_results_excel(test_proteoNetExp)

univariate_comparison_plots(test_proteoNetExp, test_results, ontology = "bp", outputDir = "./", maxGSSize = 10)

test_proteoNetExp <- simplify_contrast_summaries(test_proteoNetExp)

# go_modules_plots(test_proteoNetExp, test_results)
#
# compare_contrasts_plot(test_proteoNetExp, contrastList = list(test_contrasts))

# xfun::Rscript_call(fun = rmarkdown::render, args = list(
#     input = "D:/PPI_network_analysis/Scripts_Paper/PPI_Analysis_Script.Rmd",
#     output_file = "C:/Users/Usuario/Documents/Test/",
#     params = list(
#         output_dir = "C:/Users/Usuario/Documents/Test/",
#         proteomics_data = prot_data,
#         uniprot_column = "rownames",
#         ppi_db = ppi_db,
#         ppi_db_info=  c("Test"),
#         pheno_data = test_pheno,
#         group_var_name = "Groups",
#         clustering_algorithm = c("Leiden", "Infomaps"),
#         leiden_res_param = 0.05,
#         enrich_algorithm = "gProfiler",
#         organism = "hsapiens",
#         ontology = "BP",
#         contrasts = test_contrasts,
#         statistical_test = "z.bootstrap",
#         min_proteins = 3,
#         nrep = 19999,
#         rand.seed = 1234,
#         p.adjust.method = "fdr",
#         p.val.threshold = 0.05,
#         sigExpression = "!Term",
#         filter_results = TRUE,
#         univariate_results = test_results,
#         univariate_comp = TRUE,
#         simplify_go = TRUE,
#         compare_contrasts = TRUE,
#         compare_contrasts_list = list(test_contrasts),
#         combine_clusters = TRUE
#     )))
#
# rmarkdown::render(
#     input = "D:/PPI_network_analysis/Scripts_Paper/PPI_Analysis_Script.Rmd",
#     output_file = "C:/Users/Usuario/Documents/Test/",
#     params = list(
#         output_dir = "C:/Users/Usuario/Documents/Test/",
#         proteomics_data = prot_data,
#         uniprot_column = "rownames",
#         ppi_db = ppi_db,
#         ppi_db_info=  c("Test"),
#         pheno_data = test_pheno,
#         group_var_name = "Groups",
#         clustering_algorithm = c("Leiden", "InfomapsWeb"),
#         leiden_res_param = 0.05,
#         enrich_algorithm = "gProfiler",
#         organism = "hsapiens",
#         ontology = "GO:BP",
#         contrasts = test_contrasts,
#         statistical_test = "z.bootstrap",
#         min_proteins = 3,
#         nrep = 19999,
#         rand.seed = 123,
#         p.adjust.method_enrich = "fdr",
#         p.adjust.method = "fdr",
#         p.val.threshold = 0.05,
#         sigExpression = "!Term",
#         filter_results = TRUE,
#         univariate_results = test_results,
#         univariate_comp = TRUE,
#         simplify_go = FALSE,
#         compare_contrasts = TRUE,
#         compare_contrasts_list = list(test_contrasts),
#         combine_clusters = TRUE,
#         maxGSSize = 20
#     ))
