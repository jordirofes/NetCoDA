#'@export
#'@title GO module results distribution plot
#'@description Creates a fold-change distribution plot with the PPI module analysis results and univariate results.
#'@param GO_analysis_data The GO module results object.
#'@param univariateResults A data frame with rownames as the data identifiers (uniprots),
#'a column with name log2FC with the log2 fold-changes and a column with name
#'@param test_plot The fold-change distribution of which data will be plotted.
#'@importFrom ggplot2 ggplot geom_boxplot theme_minimal ggtitle ylab xlab theme
fc_distribution <- function(ctrsResults, univariateResults,
                         test_plot = c("termModuleResults", "moduleResults", "termResults", "univariate")){
    contrast_summary <- contrastSummary(ctrsResults)
    contrast_name <- contrastName(ctrsResults)
    contrast_tests <- contrastTests(ctrsResults)

    summarized_res <- lapply(contrast_tests, function(test_dt){
        test_dt[test_dt$adj.p.value <= 0.05 & !is.na(test_dt$adj.p.value),]
    })
    sig_prots <- lapply(names(summarized_res), function(test_id){
        test_res <- summarized_res[[test_id]]
        unis <- unique(unlist(strsplit(test_res$proteinIDs,split = "/")))
        if(is.null(unis)){return(data.frame("prots" = character(0),
                                            "type" = character(0)))}
        data.frame("prots" = unis, "type" = test_id)
    })
    sig_prots <- do.call(rbind, sig_prots)

    prot_list <- univariateResults$logFC
    names(prot_list) <- rownames(univariateResults)

    sig_prots$prot_fc <- prot_list[sig_prots$prots]
    cols <- c(
        "termModuleResults." = "#E41A1C",
        "moduleResults" = "#377EB8",
        "termResults" = "#4DAF4A",
        "univariate" = "#984EA3"
    )

    if(!any(univariateResults$adj.P.Val <= 0.05)){
        univariate_plot_dt <- data.frame("prots" = character(0),
                                         "type" = character(0),
                                         "prot_fc" = character(0))
    } else{
        univariate_plot_dt <- data.frame("prots" = rownames(univariateResults)[univariateResults$adj.P.Val <= 0.05],
                                         "type" = "univariate",
                                         "prot_fc" = univariateResults$logFC[univariateResults$adj.P.Val <= 0.05])
    }
    prot_dt <- rbind(sig_prots, univariate_plot_dt)
    prot_dt <- prot_dt[prot_dt$type %in% test_plot,]

    ggplot(prot_dt) + geom_boxplot(aes(x = type, y = abs(prot_fc), fill = type), position = "identity") +
        theme_minimal() + ggtitle(contrast_name) + ylab("Absolute log2 Fold-Change from significant proteins") +
        xlab("") + theme(legend.position = "none") + scale_fill_manual(values = cols)
}

#'@export
#'@title GO module results distribution plot
#'@description Creates a fold-change distribution plot with the PPI module analysis results and univariate results.
#'@param GO_analysis_data The GO module results object.
#'@param univariateResults A data frame with rownames as the data identifiers (uniprots),
#'a column with name log2FC with the log2 fold-changes and a column with name
#'@param test_plot The fold-change distribution of which data will be plotted.
#'@importFrom ggplot2 ggtitle theme
#'@importFrom VennDiagram draw.pairwise.venn
#'@importFrom ggpubr as_ggplot
uniprot_overlap_venn <- function(ctrsSummary, univariateResults){
    ppi_unis <- ctrsSummary$proteinIDs

    ppi_unis <- unique(unlist(strsplit(ppi_unis,split = "/")))

    univariate_uniprots <- rownames(univariateResults)[univariateResults$adj.P.Val <= 0.05]

    if(length(ppi_unis) == 0 & length(univariate_uniprots) == 0){return(NULL)}
    rotation_degree <- ifelse(length(univariate_uniprots) < length(ppi_unis), 180, 0)

    venn_plot <- draw.pairwise.venn(area1 = length(univariate_uniprots), area2 =length(ppi_unis),
                                    cross.area = length(intersect(ppi_unis, univariate_uniprots)),
                                    category = c("Univariate Uniprots", "PPI Uniprots"),
                                    fill = c("indianred1", "steelblue1"), ind = FALSE, lty = "blank", cat.pos = 12,
                                    rotation.degree = rotation_degree)
    venn_plot <- as_ggplot(venn_plot)
    venn_plot + ggtitle(unique(ctrsSummary$contrastName)) +
        theme(plot.title = element_text(hjust = 0.5))
}

#'@export
#'@title GO module results distribution plot
#'@description Creates a fold-change distribution plot with the PPI module analysis results and univariate results.
#'@param GO_analysis_data The GO module results object.
#'@param univariateResults A data frame with rownames as the data identifiers (uniprots),
#'a column with name log2FC with the log2 fold-changes and a column with name
#'@param test_plot The fold-change distribution of which data will be plotted.
#'@importFrom gprofiler2 gost
#'@importFrom clusterProfiler gseGO
#'@importFrom ggplot2 ggtitle theme
#'@importFrom VennDiagram draw.pairwise.venn
#'@importFrom ggpubr as_ggplot
go_overlap_venn <- function(ctrsSummary, univariateResults, enrichTest,
                            ontology = "BP", organismORA = "hsapiens", organismGSEA = "org.Hs.eg.db", maxGSSize){
    switch(enrichTest, "ora" = {
        univ_res_ordered <- univariateResults[order(univariateResults$adj.P.Val), , drop = FALSE]
        enrich_unis <- rownames(univ_res_ordered)[univ_res_ordered$adj.P.Val <= 0.05]

        if(length(enrich_unis) == 0){
            set1 <- character(0)
        } else{
            ontology <- paste0("GO:", ontology)
            univariate_enrich <- gost(enrich_unis, custom_bg = rownames(univ_res_ordered),
                                      organism = organismORA, correction_method = "gSCS",
                                      sources = ontology)
            set1 <- univariate_enrich$result$term_id
        }

    }, "gsea" = {
        univariateResults <- univariateResults[!is.na(univariateResults$logFC),]

        gene_list <- univariateResults$logFC[order(univariateResults$logFC, decreasing = TRUE)]
        names(gene_list) <- rownames(univariateResults)[order(univariateResults$logFC, decreasing = TRUE)]
        gse_res <- gseGO(geneList=gene_list,
              ont = ontology,
              keyType = "UNIPROT",
              minGSSize = 3,
              maxGSSize = maxGSSize,
              pvalueCutoff = 0.05,
              verbose = TRUE,
              OrgDb = organismGSEA,
              pAdjustMethod = "BH", seed = TRUE)
        set1 <- gse_res@result$ID
    })

    set2 <- ctrsSummary$termID
    if(length(set1) == 0 & length(set2) == 0){return(NULL)}
    rotation_degree <- ifelse(length(set1) < length(set2), 180, 0)

    venn_plot <- draw.pairwise.venn(length(set1), length(set2), length(intersect(set1, set2)),
                                                 category = c("Univariate GOs", "PPI GOs"),
                                                 fill = c("indianred1", "steelblue1"),
                                                 ind = FALSE, lty = "blank", cat.pos = 12,
                                                 rotation.degree = rotation_degree)
    venn_plot <- as_ggplot(venn_plot)
    venn_plot + ggtitle(unique(ctrsSummary$contrastName)) +
              theme(plot.title = element_text(hjust = 0.5))
}
