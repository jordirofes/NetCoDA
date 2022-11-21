#'@export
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
                simplified_go <- ProteoNet:::simplify_go_vector(go_vector = ora_results$term_id,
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
                simplified_go <- simplify_go_vector(go_vector = gse_results$ID,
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
