#'@export
#'@importFrom openxlsx createStyle createWorkbook addWorksheet setColWidths writeData addStyle saveWorkbook
export_results_excel <- function(contrasts, output_dir = "./", file_name = "PPI_Results"){

    sig_format <- createStyle(fgFill = "palegreen2")
    non_sig_format <- createStyle(fgFill = "salmon")
    dt_workbook <- createWorkbook()
    for(x in seq_along(contrasts)){
        dt <- contrasts[[x]]
        contrast_name <- names(contrasts)[x]
        # if(length(dt) == 0){next}
        addWorksheet(dt_workbook, sheetName = contrast_name)
        setColWidths(dt_workbook, sheet = contrast_name, cols = 4, widths = 65)
        writeData(dt_workbook, sheet = contrast_name, x = dt,
                  startCol = 1, startRow = 1, colNames = TRUE, rowNames = FALSE)
        for(column_id in 5:7){
            addStyle(dt_workbook, sheet = contrast_name, cols = column_id,
                              rows = which(dt[[column_id]]) + 1,
                          style = sig_format)
            addStyle(dt_workbook, sheet = contrast_name, cols = column_id,
                              rows = which(!dt[[column_id]]) + 1,
                        style = non_sig_format)
        }
    }
    saveWorkbook(dt_workbook,
                 file = paste0(output_dir, file_name, ".xlsx"),
                 overwrite = TRUE)
}

#'@export
#'@importFrom gprofiler2 gost
#'@importFrom openxlsx createStyle createWorkbook addWorksheet setColWidths writeData addStyle saveWorkbook
#'@importFrom clusterProfiler gseGO
univariate_GO_test_results <- function(univariate_results_list, enrich_test,
                                    ontology = "BP", organism_ora = "hsapiens",
                                    organism_gsea = "org.Hs.eg.db", output_dir = "./",
                                    simplify = FALSE, go_type = "in", output_name = "results"){
    switch(enrich_test, "ora" = {
        ontology_id <- toupper(ontology)
        ontology_id <- paste0("GO:", ontology_id)
        dt_workbook <- createWorkbook()
        for(univariate_results_id in seq_along(univariate_results_list)){

            univariate_results <- univariate_results_list[[univariate_results_id]]
            univ_res_ordered <- univariate_results[order(univariate_results$adj.P.Val), , drop = FALSE]
            enrich_unis <- rownames(univ_res_ordered)[univ_res_ordered$adj.P.Val <= 0.05]

            ctrs_name <- names(univariate_results_list)[univariate_results_id]
            addWorksheet(dt_workbook, sheetName = ctrs_name)
            if(length(enrich_unis) == 0){
                next
            } else{
                univariate_enrich <- gost(enrich_unis, custom_bg = rownames(univ_res_ordered),
                                          organism = organism_ora, correction_method = "gSCS",
                                          sources = ontology_id)
                ora_results <- univariate_enrich$result
            }
            if(is.null(univariate_enrich)){next}
            if(simplify){
                simplified_go <- .simplify_go_vector(go_vector = ora_results$term_id,
                                               ontology = tolower(ontology),
                                               go_type = go_type)
                ora_results <- ora_results[ora_results$term_id %in% simplified_go,]
            }

            setColWidths(dt_workbook, sheet = ctrs_name, cols = 11, widths = "auto")
            writeData(dt_workbook, sheet = ctrs_name, x = ora_results,
                      startCol = 1, startRow = 1, colNames = TRUE, rowNames = FALSE)
        }
        saveWorkbook(dt_workbook,
                     file = paste0(output_dir, "Univariate_ORA_", ontology, "_",
                                   output_name, ".xlsx"),
                     overwrite = TRUE)
    }, "gsea" = {
        dt_workbook <- createWorkbook()
        for(univariate_results_id in seq_along(univariate_results_list)){
            ctrs_name <- names(univariate_results_list)[univariate_results_id]
            addWorksheet(dt_workbook, sheetName = ctrs_name)

            univariate_results <- univariate_results_list[[univariate_results_id]]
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
            gse_results <- gse_res@result
            if(simplify){
                simplified_go <- .simplify_go_vector(go_vector = gse_results$ID,
                                               ontology = tolower(ontology),
                                               go_type = go_type)
                gse_results <- gse_results[gse_results$ID %in% simplified_go,]
            }

            setColWidths(dt_workbook, sheet = ctrs_name, cols = 2, widths = "auto")
            writeData(dt_workbook, sheet = ctrs_name, x = gse_results,
                      startCol = 1, startRow = 1, colNames = TRUE, rowNames = FALSE)
        }
        saveWorkbook(dt_workbook,
                     file = paste0(output_dir, "Univariate_GSEA_", ontology, "_",
                                   output_name , ".xlsx"),
                     overwrite = TRUE)
    })
}

#'@export
results_plot <- function(module_analysis_results, univariate_results,
                         simplify_go = TRUE, ontology, univariate_comp = TRUE, output_dir,
                         sig_test_threshold = 1/3, sig_test = c("GO_module", "module", "GO_network"),
                         compare_contrasts = FALSE, compare_contrasts_list){

    summarized_results <- lapply(module_analysis_results,
                                 ProteoNet:::summarize_go_module_analysis,
                                 sig_test_threshold = sig_test_threshold, sig_test = sig_test)
    cols_ordered <- c("contrast", "module", "term_id", "term_description",
                        "module_sig", "go_term_sig", "go_module_sig",
                        "Module_mean_FC", "GO_Term_mean_FC", "GO_Module_mean_FC",
                        "Module_adj_pvalue", "GO_Term_adj_pvalue", "GO_module_adj_pvalue",
                        "significant_module_terms", "significant_go_module_terms_num")
    ppi_results <- lapply(summarized_results, function(contrast){

        contrast$p_val_summary <- contrast$p_val_summary[,cols_ordered]
        contrast$p_val_summary$GO_Uniprot <- contrast$data_summary$GO_Module_data$data_names

        if(nrow(contrast$p_val_summary) == 0){
            contrast$p_val_summary$Module_Percentage <- character(0)
            return(contrast)
        }
        go_module_lengths <- sapply(strsplit(contrast$data_summary$GO_Module_data$data_names, ";"), length)
        module_lengths <- sapply(strsplit(contrast$data_summary$Module_data$data_names, split = ";"), length)

        contrast$p_val_summary$Module_Percentage <- go_module_lengths/module_lengths
        return(contrast)
    })
    export_results_excel(lapply(ppi_results, function(contrast){contrast$p_val_summary}), output_dir,
                         file_name = "Unfiltered_Results")

    ppi_results <- lapply(ppi_results, function(contrast){
        keep_GOs <- !contrast$p_val_summary$go_term_sig
        contrast$data_summary <- lapply(contrast$data_summary, function(dt){
            dt[keep_GOs,]
        })
        contrast$p_val_summary <- contrast$p_val_summary[keep_GOs,]
        return(contrast)
    })

    if(univariate_comp){
        pdf(paste0(output_dir, "venn_diagram_GO_ORA_PPI_all_bg.pdf"))
        for(x in seq_along(ppi_results)){
            ctrs_results <- ppi_results[[x]]
            univariate_dt <- univariate_results[[x]]

            print(go_overlap_venn(GO_analysis_data = ctrs_results,
                                  univariate_results = univariate_dt,
                                  ctrs_name = names(ppi_results)[x],
                                  enrich_test = "ora"))
        }
        dev.off()

        pdf(paste0(output_dir, "venn_diagram_GO_GSEA_PPI_all_bg.pdf"))
        for(x in seq_along(ppi_results)){
            ctrs_results <- ppi_results[[x]]
            univariate_dt <- univariate_results[[x]]

            print(go_overlap_venn(GO_analysis_data = ctrs_results,
                                  univariate_results = univariate_dt,
                                  ctrs_name = names(ppi_results)[x],
                                  enrich_test = "gsea"))
        }
        dev.off()

        pdf(paste0(output_dir, "venn_diagram_Uniprot_univariant_PPI_all_bg.pdf"))
        for(x in seq_along(ppi_results)){
            ctrs_results <- ppi_results[[x]]
            univariate_dt <- univariate_results[[x]]
            print(uniprot_overlap_venn(ctrs_results, univariate_dt, names(ppi_results)[x]))
        }
        dev.off()

        pdf(paste0(output_dir, "distribution_fc_all_bg.pdf"))
        for(x in seq_along(module_analysis_results)){
            ctrs_results <- module_analysis_results[[x]]

            univariate_dt <- univariate_results[[x]]
            print(fc_distribution(GO_analysis_data = ctrs_results,
                                test_plot = c("GO_module_results", "Univariate"),
                                univariate_results = univariate_dt, ctrs_name = names(module_analysis_results)[x]))
        }
        dev.off()
    }
    if(simplify_go){
        ppi_results <- lapply(ppi_results, function(dt){
            if(nrow(dt$p_val_summary) == 0){return(dt)}
            specific_module_go <- lapply(unique(dt$p_val_summary$module), function(module_id){

                module_dt <- dt$p_val_summary[dt$p_val_summary$module == module_id,]
                specific_go <- .simplify_go_vector(go_vector = module_dt$term_id,
                                           ontology = tolower(ontology), go_type = "in")
                specific_go_dt <- module_dt[module_dt$term_id %in% specific_go,]
                paste(specific_go_dt$module, specific_go_dt$term_id)
            })
            specific_module_go <- unlist(specific_module_go)
            module_go <- paste(dt$p_val_summary$module, dt$p_val_summary$term_id)
            keep_go <- module_go %in% specific_module_go

            dt$p_val_summary <- dt$p_val_summary[keep_go,]
            dt$data_summary <- lapply(dt$data_summary, function(x){
                x[keep_go,]
            })
            return(dt)
        })
    }

    for (i in seq_along(ppi_results)){
        contrs_results <- ppi_results[[i]]
        univariate_sig <- univariate_results[[i]]

        pdf(paste0(output_dir, "violin_plot_results_filtered",
                   names(ppi_results)[i], ".pdf"))
        print(significant_violin_plot(contrs_results, univariate_sig = univariate_sig))
        dev.off()
    }
    for (i in seq_along(ppi_results)){
        contrs_results <- ppi_results[[i]]
        pdf(paste0(output_dir, "violin_module_plot_results_",
                   names(ppi_results)[i], ".pdf"))
        print(significant_module_violin_plot(contrs_results))
        dev.off()
    }

    export_results_excel(lapply(ppi_results, function(contrast){contrast$p_val_summary}), output_dir, "PPI_Results")

    if(compare_contrasts){
        compare_contrasts_plot(ppi_results,
                               contrast_list = compare_contrasts_list,
                               output_dir = output_dir,
                               combine_pdf = TRUE)
    }
}
