
#'@export
#'@title Export module PPI analysis results
#'@description Exports a list of contrastSummary objects into excel sheets.
#'@inheritParams setPPIdb
#'@inheritParams simplify_contrast_summaries
#'@param outputDir The the output dir were the file will be saved (must end with '/')
#'@param fileName An optional file name given to the output. It defaults to PPI_Results.
#'@param col_widths Column widths
#'@param col_sig Columns that correspond to the significance of the test and marks them with colors
#'@importFrom openxlsx createStyle createWorkbook addWorksheet setColWidths writeData addStyle saveWorkbook
setGeneric("export_results_excel", def = function(object, outputDir = "./", fileName = "PPI_Results", contrast, col_widths = 5, col_sig = 6:8){
    standardGeneric("export_results_excel")
})

#'@rdname export_results_excel
setMethod("export_results_excel", signature = c("NetCoDAExp"), function(object, outputDir = "./", fileName = "PPI_Results", contrast, col_widths = 5, col_sig = 6:8){
    if(missing(contrast)){
        contrasts_results <- contrastSummary(object)
        contrasts_names <- contrastName(object)
    } else{
        contrasts_results <- contrastSummary(object, contrast = contrast)
        contrasts_names <- contrastName(object, contrast = contrast)
    }
    .export_excel(contrasts_results = contrasts_results, outputDir = outputDir,
                fileName = fileName, contrasts_names = contrasts_names,
                col_widths = col_widths, col_sig = col_sig)
})

#'@rdname export_results_excel
setMethod("export_results_excel", signature = c("list"), function(object, outputDir = "./",
                                                                  fileName = "PPI_Results", col_widths = 5, col_sig = 6:8){
    .export_excel(contrasts_results = object, outputDir = outputDir,
                fileName = fileName, contrasts_names = names(object),
                col_widths = col_widths, col_sig = col_sig)
})

.export_excel <- function(contrasts_results, outputDir = "./",
                        fileName = "PPI_Results", contrasts_names,
                        col_widths, col_sig){
    sig_format <- createStyle(fgFill = "palegreen2")
    non_sig_format <- createStyle(fgFill = "salmon")
    dt_workbook <- createWorkbook()
    for(x in seq_along(contrasts_results)){
        dt <- contrasts_results[[x]]
        sheet_name <- make.names(contrasts_names[x])
        # if(length(dt) == 0){next}
        addWorksheet(dt_workbook, sheetName = sheet_name)
        setColWidths(dt_workbook, sheet = sheet_name, cols = col_widths, widths = 65)
        writeData(dt_workbook, sheet = sheet_name, x = dt,
                  startCol = 1, startRow = 1, colNames = TRUE, rowNames = FALSE)
        if(!is.null(col_sig)){
            for(column_id in col_sig){
                addStyle(dt_workbook, sheet = sheet_name, cols = column_id,
                         rows = which(dt[[column_id]]) + 1,
                         style = sig_format)
                addStyle(dt_workbook, sheet = sheet_name, cols = column_id,
                         rows = which(!dt[[column_id]]) + 1,
                         style = non_sig_format)
            }
        }
    }
    saveWorkbook(dt_workbook,
                 file = paste0(outputDir, fileName, ".xlsx"),
                 overwrite = TRUE)
}


#'@title Univariate GO results
#'@description Generates univariate overrepresentation analysis (ORA) and gene
#'  set enrichment analysis (GSEA) results from a list univariate results.
#'@param univariateResultsList A list of data frames with columns adj.P.Val and logFC and rownames the protein identifiers.
#'@param enrichTest One of ORA or GSEA that indicates the test to perform.
#'@param organismORA Organism database to be used in ORA analysis (hsapiens, mmusculus...). See \code{\link{gost}} for more information.
#'@param organismGSEA Organism database to be used in the GSEA analysis. See the \code{\link{AnnotationDb-class}} for more information.
#'@param simplify Boolean that indicates if GO terms have to be simplified and only keep the most specific or inespecific terms.
#'@inheritParams export_results_excel
#'@inheritParams simplify_contrast_summaries
#'@importFrom gprofiler2 gost
#'@importFrom openxlsx createStyle createWorkbook addWorksheet setColWidths writeData addStyle saveWorkbook
#'@importFrom clusterProfiler gseGO
#'@importFrom grDevices pdf dev.off
univariate_GO_test_results <- function(univariateResultsList, enrichTest,
                                       ontology = "BP", organismORA = "hsapiens",
                                       organismGSEA = "org.Hs.eg.db", outputDir = "./",
                                       simplify = FALSE, goType = "specific", fileName = "results"){
    switch(goType,
           "specific" = {goType <- "in"},
           "general" = {goType <- "out"})

    switch(enrichTest, "ora" = {
        ontology_id <- toupper(ontology)
        ontology_id <- paste0("GO:", ontology_id)
        dt_workbook <- createWorkbook()
        for(univariate_results_id in seq_along(univariateResultsList)){
            ctrs_name <- names(univariateResultsList)[univariate_results_id]
            univariate_results <- univariateResultsList[[univariate_results_id]]
            univ_res_ordered <- univariate_results[order(univariate_results$adj.P.Val), , drop = FALSE]
            enrich_unis <- rownames(univ_res_ordered)[univ_res_ordered$adj.P.Val <= 0.05]

            sheet_name <- paste("Contrast", univariate_results_id)
            addWorksheet(dt_workbook, sheetName = sheet_name)
            if(length(enrich_unis) == 0){
                next
            } else{
                univariate_enrich <- gost(enrich_unis, custom_bg = rownames(univ_res_ordered),
                                          organism = organismORA, correction_method = "gSCS",
                                          sources = ontology_id)
                ora_results <- univariate_enrich$result
            }
            if(is.null(univariate_enrich)){next}
            if(simplify){
                simplified_go <- .simplify_go_vector(go_vector = ora_results$term_id,
                                                     ontology = tolower(ontology),
                                                     go_type = goType)
                ora_results <- ora_results[ora_results$term_id %in% simplified_go,]
            }

            setColWidths(dt_workbook, sheet = ctrs_name, cols = 11, widths = "auto")
            writeData(dt_workbook, sheet = ctrs_name, x = ora_results,
                      startCol = 1, startRow = 1, colNames = TRUE, rowNames = FALSE)
        }
        saveWorkbook(dt_workbook,
                     file = paste0(outputDir, "Univariate_ORA_", ontology, "_",
                                   fileName, ".xlsx"),
                     overwrite = TRUE)
    }, "gsea" = {
        dt_workbook <- createWorkbook()
        for(univariate_results_id in seq_along(univariateResultsList)){
            ctrs_name <- names(univariateResultsList)[univariate_results_id]
            addWorksheet(dt_workbook, sheetName = ctrs_name)

            univariate_results <- univariateResultsList[[univariate_results_id]]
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
                             OrgDb = organismGSEA,
                             pAdjustMethod = "BH", seed = TRUE)
            gse_results <- gse_res@result
            if(simplify){
                simplified_go <- .simplify_go_vector(go_vector = gse_results$ID,
                                                     ontology = tolower(ontology),
                                                     go_type = goType)
                gse_results <- gse_results[gse_results$ID %in% simplified_go,]
            }

            setColWidths(dt_workbook, sheet = ctrs_name, cols = 2, widths = "auto")
            writeData(dt_workbook, sheet = ctrs_name, x = gse_results,
                      startCol = 1, startRow = 1, colNames = TRUE, rowNames = FALSE)
        }
        saveWorkbook(dt_workbook,
                     file = paste0(outputDir, "Univariate_GSEA_", ontology, "_",
                                   fileName , ".xlsx"),
                     overwrite = TRUE)
    })
}

#'@title Univariate Comparison Plots
#'@description Generates univariate overrepresentation analysis (ORA) and gene
#'  set enrichment analysis (GSEA) results from a list univariate results.
#'@param univariateResultsList A list of data frames with columns adj.P.Val and logFC and rownames the protein identifiers.
#'@param maxGSSize Maximum GSSize for gsea analysis.
#'@inheritParams univariate_comparison_plots
#'@inheritParams export_results_excel
#'@inheritParams simplify_contrast_summaries
#'@inheritParams modulePPIanalysis
#'@inheritParams univariate_GO_test_results
#'@export
#'@importFrom grDevices pdf dev.off
univariate_comparison_plots <- function(object, univariateResultsList,
                                        contrast, ontology, outputDir = "./",
                                        organismORA = "hsapiens",
                                        organismGSEA = "org.Hs.eg.db",
                                        maxGSSize = 800){
    if(missing(contrast)){
        contrast_results_list <- contrastResults(object)
    } else{
        contrast_results_list <- contrastResults(object, contrast)
    }

    pdf(paste0(outputDir, "venn_diagram_GO_ORA_PPI_all_bg.pdf"))
    for(x in seq_along(contrast_results_list)){
        ctrs_results <- contrastSummary(contrast_results_list[[x]])
        univariateResults <- univariateResultsList[[x]]

        print(go_overlap_venn(ctrsSummary = ctrs_results,
                              univariateResults = univariateResults,
                              enrichTest = "ora", organismORA = organismORA))
    }
    dev.off()

    pdf(paste0(outputDir, "venn_diagram_GO_GSEA_PPI_all_bg.pdf"))
    for(x in seq_along(contrast_results_list)){
        ctrs_results <- contrastSummary(contrast_results_list[[x]])
        univariateResults <- univariateResultsList[[x]]

        print(go_overlap_venn(ctrsSummary = ctrs_results,
                              univariateResults = univariateResults,
                              enrichTest = "gsea", maxGSSize = maxGSSize,
                              organismGSEA = organismGSEA))
    }
    dev.off()

    pdf(paste0(outputDir, "venn_diagram_Uniprot_univariant_PPI_all_bg.pdf"))
    for(x in seq_along(contrast_results_list)){
        ctrs_results <- contrastSummary(contrast_results_list[[x]])
        univariateResults <- univariateResultsList[[x]]
        print(uniprot_overlap_venn(ctrsSummary = ctrs_results,
                                   univariateResults = univariateResults))
    }
    dev.off()

    pdf(paste0(outputDir, "distribution_fc_all_bg.pdf"))
    for(x in seq_along(contrast_results_list)){
        ctrs_results <- contrast_results_list[[x]]
        univariateResults <- univariateResultsList[[x]]
        print(fc_distribution(ctrsResults = ctrs_results,
                              test_plot = c("moduleResults", "moduleTermResults", "univariate"),
                              univariateResults = univariateResults))
    }
    dev.off()
}

#'@title GO modules plots
#'@description Generates GO modules plots to visualize the results.
#'@inheritParams univariate_comparison_plots
#' @export
go_modules_plots <- function(object, univariateResultsList, contrast, outputDir = "./"){

    if(missing(contrast)){
        contrast_results_list <- contrastResults(object)
    } else{
        contrast_results_list <- contrastResults(object, contrast)
    }

    for (i in seq_along(contrast_results_list)){
        contrast_results <- contrast_results_list[[i]]
        univariateResults <- univariateResultsList[[i]]

        pdf(paste0(outputDir, "violin_plot_results_filtered_",
                   make.names(contrastName(contrast_results)), ".pdf"))
        print(significant_violin_plot(contrast_results,
                                      univariateResults = univariateResults))
        dev.off()
    }
    for (i in seq_along(contrast_results_list)){
        contrast_results <- contrast_results_list[[i]]
        pdf(paste0(outputDir, "violin_module_plot_results_",
                   make.names(contrastName(contrast_results)), ".pdf"))
        print(significant_module_violin_plot(contrast_results))
        dev.off()
    }
}




