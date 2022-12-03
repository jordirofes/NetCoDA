#'@export
#'@title GO module results distribution plot
#'@description Creates a fold-change distribution plot with the PPI module analysis results and univariate results.
#'@param GO_analysis_data The GO module results object.
#'@param univariate_results A data frame with rownames as the data identifiers (uniprots),
#'a column with name log2FC with the log2 fold-changes and a column with name
#'@param test_plot The fold-change distribution of which data will be plotted.
#'@importFrom ggplot2 ggplot geom_boxplot theme_minimal ggtitle ylab xlab theme
fc_distribution <- function(GO_analysis_data, univariate_results, ctrs_name,
                         test_plot = c("GO_module_results", "module_results", "GO_network_results", "Univariate")){
    summarized_res <- lapply(GO_analysis_data[1:3], function(test_dt){
        test_dt[test_dt$adj.p.value <= 0.05 & !is.na(test_dt$adj.p.value),]
    })

    sig_prots <- lapply(names(summarized_res), function(test_id){
        test_res <- summarized_res[[test_id]]
        unis <- unique(unlist(strsplit(test_res$data_names,split = ";")))
        if(is.null(unis)){return(data.frame("prots" = character(0),
                                            "type" = character(0)))}
        data.frame("prots" = unis, "type" = test_id)
    })
    sig_prots <- do.call(rbind, sig_prots)

    prot_list <- univariate_results$logFC
    names(prot_list) <- rownames(univariate_results)

    sig_prots$prot_fc <- prot_list[sig_prots$prots]

    if(!any(univariate_results$adj.P.Val <= 0.05)){
        univariate_plot_dt <- data.frame("prots" = character(0),
                                         "type" = character(0),
                                         "prot_fc" = character(0))
    } else{
        univariate_plot_dt <- data.frame("prots" = rownames(univariate_results)[univariate_results$adj.P.Val <= 0.05],
                                         "type" = "Univariate",
                                         "prot_fc" = univariate_results$logFC[univariate_results$adj.P.Val <= 0.05])
    }
    prot_dt <- rbind(sig_prots, univariate_plot_dt)
    prot_dt <- prot_dt[prot_dt$type %in% test_plot,]

    ggplot(prot_dt) + geom_boxplot(aes(x = type, y = abs(prot_fc), fill = type), position = "identity") +
        theme_minimal() + ggtitle(ctrs_name) + ylab("Absolute log2 Fold-Change from significant proteins") + xlab("") + theme(legend.position = "none")
}

#'@export
#'@title GO module results distribution plot
#'@description Creates a fold-change distribution plot with the PPI module analysis results and univariate results.
#'@param GO_analysis_data The GO module results object.
#'@param univariate_results A data frame with rownames as the data identifiers (uniprots),
#'a column with name log2FC with the log2 fold-changes and a column with name
#'@param test_plot The fold-change distribution of which data will be plotted.
#'@importFrom ggplot2 ggtitle theme
#'@importFrom VennDiagram draw.pairwise.venn
#'@importFrom ggpubr as_ggplot
uniprot_overlap_venn <- function(GO_analysis_data, univariate_results, ctrs_name){
    ppi_unis <- GO_analysis_data$data_summary$GO_Module_data$data_names

    ppi_unis <- unique(unlist(strsplit(ppi_unis,split = ";")))

    univariate_uniprots <- rownames(univariate_results)[univariate_results$adj.P.Val <= 0.05]

    if(length(ppi_unis) == 0 & length(univariate_uniprots) == 0){return(NULL)}
    rotation_degree <- ifelse(length(univariate_uniprots) < length(ppi_unis), 180, 0)

    venn_plot <- draw.pairwise.venn(area1 = length(univariate_uniprots), area2 =length(ppi_unis),
                                    cross.area = length(intersect(ppi_unis, univariate_uniprots)),
                                    category = c("Univariate Uniprots", "PPI Uniprots"),
                                    fill = c("indianred1", "steelblue1"), ind = FALSE, lty = "blank", cat.pos = 12,
                                    rotation.degree = rotation_degree)
    venn_plot <- as_ggplot(venn_plot)
    venn_plot + ggtitle(ctrs_name) +
        theme(plot.title = element_text(hjust = 0.5))
}

#'@export
#'@title GO module results distribution plot
#'@description Creates a fold-change distribution plot with the PPI module analysis results and univariate results.
#'@param GO_analysis_data The GO module results object.
#'@param univariate_results A data frame with rownames as the data identifiers (uniprots),
#'a column with name log2FC with the log2 fold-changes and a column with name
#'@param test_plot The fold-change distribution of which data will be plotted.
#'@importFrom gprofiler2 gost
#'@importFrom clusterProfiler gseGO
#'@importFrom ggplot2 ggtitle theme
#'@importFrom VennDiagram draw.pairwise.venn
#'@importFrom ggpubr as_ggplot
go_overlap_venn <- function(GO_analysis_data, univariate_results, ctrs_name, enrich_test,
                            ontology = "BP", organism_ora = "hsapiens", organism_gsea = "org.Hs.eg.db"){
    switch(enrich_test, "ora" = {
        univ_res_ordered <- univariate_results[order(univariate_results$adj.P.Val), , drop = FALSE]
        enrich_unis <- rownames(univ_res_ordered)[univ_res_ordered$adj.P.Val <= 0.05]

        if(length(enrich_unis) == 0){
            set1 <- character(0)
        } else{
            ontology <- paste0("GO:", ontology)
            univariate_enrich <- gost(enrich_unis, custom_bg = rownames(univ_res_ordered),
                                      organism = organism_ora, correction_method = "gSCS",
                                      sources = ontology)
            set1 <- univariate_enrich$result$term_id
        }

    }, "gsea" = {
        univariate_results <- univariate_results[!is.na(univariate_results$logFC),]

        gene_list <- univariate_results$logFC[order(univariate_results$logFC, decreasing = TRUE)]
        names(gene_list) <- rownames(univariate_results)[order(univariate_results$logFC, decreasing = TRUE)]
        gse_res <- gseGO(geneList=gene_list,
              ont = ontology,
              keyType = "UNIPROT",
              minGSSize = 3,
              maxGSSize = 800,
              pvalueCutoff = 0.05,
              verbose = TRUE,
              OrgDb = organism_gsea,
              pAdjustMethod = "BH", seed = TRUE)
        set1 <- gse_res@result$ID
    })

    set2 <- GO_analysis_data$data_summary$GO_Module_data$term_id
    if(length(set1) == 0 & length(set2) == 0){return(NULL)}
    rotation_degree <- ifelse(length(set1) < length(set2), 180, 0)


    venn_plot <- draw.pairwise.venn(length(set1), length(set2), length(intersect(set1, set2)),
                                                 category = c("Univariate GOs", "PPI GOs"),
                                                 fill = c("indianred1", "steelblue1"),
                                                 ind = FALSE, lty = "blank", cat.pos = 12,
                                                 rotation.degree = rotation_degree)
    venn_plot <- as_ggplot(venn_plot)
    venn_plot + ggtitle(ctrs_name) +
              theme(plot.title = element_text(hjust = 0.5))
}
