#### Final Plots/Results ####

#'@export
#'@title GO term simplification
#'@description Filters the list of significant GO for each module by creating a GO hierachy network
#'and keeping all leaf nodes (unspecific) or root nodes (specific).
#'@param GO_analysis_data The GO module results object.
#'@param ontology The ontology used in the analysis: bp, cc or mf.
#'@param go_type The type of GO to keep: `specific` or `general`.
simplify_module_tests <- function(GO_analysis_data, ontology = "bp", go_type = "specific"){
    switch(go_type,
           "specific" = {go_type <- "in"},
           "general" = {go_type <- "out"})
    go_network <- makeGOGraph(ontology)
    go_network <- graph_from_graphnel(go_network)
    go_module_data <- GO_analysis_data$GO_module_results$allDetected[GO_analysis_data$GO_module_results$allDetected$adj.p.value <= 0.05,]
    go_module_selected_terms <- lapply(unique(go_module_data$module), function(module){
        module_terms <- go_module_data$term_id[go_module_data$module == module]
        module_terms <- module_terms[module_terms %in% names(V(go_network))]
        filtered_graph <- subgraph(go_network, vids = module_terms)
        degree_dist <- degree(filtered_graph, mode = go_type)
        names(degree_dist)[degree_dist == 0]
    })
    go_module_selected_terms <- unique(unlist(go_module_selected_terms))
    GO_analysis_data$GO_module_results <- lapply(GO_analysis_data$GO_module_results, function(go_res){
        go_res[GO_analysis_data$GO_module_results$allDetected$term_id %in% go_module_selected_terms & GO_analysis_data$GO_module_results$allDetected$adj.p.value <= 0.05,]
    })
    GO_analysis_data
}


summarize_go_module_analysis <- function(GO_analysis_data, GO_net_threshold = 2/3,
                                        GO_net_test = c("allSameGOnet", "allModule", "allDetected"),
                                        sig_test_threshold = 2/3,
                                        sig_test = c("GO_module", "module", "GO_network"),
                                        adj.pvalue = 0.05,
                                        remove_go = TRUE){
    go_module_tests <- names(GO_analysis_data[[2]])

    go_module_data <- GO_analysis_data[[2]][["allDetected"]]

    if(dim(go_module_data)[1] == 0){
        return(list(data_summary = list(GO_Module_data = data.frame(),
                                                 Module_data = data.frame(),
                                                 GO_data = data.frame()),
                             p_val_summary = data.frame()))
    }

    go_module_data$type <- "GO Term Module"

    go_res <- go_module_data[,c("contrast", "module",
                                "term_id","term_description")]

    go_res$GO_Module_mean_FC <- go_module_data[,c("mean_fc")]

    for(test in go_module_tests){
        go_res[paste0(test, "_adj_pvalue")] <- GO_analysis_data[[2]][[test]]["adj.p.value"]
    }

    module_data <- GO_analysis_data[[1]]
    module_data <- module_data[sapply(go_res$module, function(module_id){which(module_data$module == module_id)}),]
    module_data$term_id <- go_res$term_id
    module_data$term_description <- go_res$term_description
    module_data$type <- "Module"
    module_data$test <- "Module_Test"

    go_res$Module_mean_FC <- module_data[,c("mean_fc")]
    go_res$Module_adj_pvalue <- module_data[,c("adj.p.value")]
    go_data <- GO_analysis_data[[3]]
    go_data <- go_data[sapply(go_res$term_id, function(term){which(go_data$term_id == term)}),]
    go_data$module <- go_res$module
    go_data$type <- "GO Term"

    go_res$GO_Term_mean_FC <- go_data[,c("mean_fc")]
    go_res$GO_Term_adj_pvalue <- go_data[,c("adj.p.value")]

    go_module_sig <- apply(go_res[paste0(GO_net_test, "_adj_pvalue")], 1,
                           function(p_vals){
                               return(data.frame("significant" = (sum(p_vals <= adj.pvalue)/length(p_vals)) >= GO_net_threshold,
                                      "significant_num" = sum(p_vals <= adj.pvalue)))
                           }
    )
    go_module_sig <- do.call(rbind, go_module_sig)
    go_res$go_module_sig <- go_module_sig$significant

    sig_res <- data.frame("module" = go_res$Module_adj_pvalue <= adj.pvalue,
                          "GO_module" = go_module_sig$significant,
                          "GO_network" = go_res$GO_Term_adj_pvalue <= adj.pvalue)

    significant_module_terms <- apply(sig_res[sig_test], 1, function(p_vals){
        sum(p_vals)/length(p_vals) >= sig_test_threshold
    })

    go_res$module_sig <- sig_res$module
    go_res$go_term_sig <- sig_res$GO_network
    go_res$significant_module_terms <- significant_module_terms
    go_res$significant_go_module_terms_num <- go_module_sig[["significant_num"]]

    module_data$significant <- sig_res$module
    module_data$significant_num <- as.numeric(sig_res$module)

    go_data$significant <- sig_res$GO_network
    go_data$significant_num <- as.numeric(sig_res$GO_network)

    go_module_data$significant <- go_module_sig[["significant"]]
    go_module_data$significant_num <- go_module_sig[["significant_num"]]

    if(remove_go){
        full_summary <- list(data_summary = list(GO_Module_data = go_module_data[significant_module_terms,],
                                                 Module_data = module_data[significant_module_terms,],
                                                 GO_data = go_data[significant_module_terms,]),
                             p_val_summary = go_res[significant_module_terms,])
    } else{
        full_summary <- list(data_summary = list(GO_Module_data = go_module_data,
                                                 Module_data = module_data,
                                                 GO_data = go_data),
                             p_val_summary = go_res)
    }

    full_summary
}

#'@export
#'@title GO module results table
#'@description Creates a html table with the fold-change of the modules, go_modules and
#'go_network and marks them if they are up or down-regulated
#'@param GO_analysis_data The GO module results object.
#'@param sig_test_threshold The percentage of tests that should be significant to report.
#'@param adj.pvalue The adjusted p-value to report a test as significant.
#'@param remove_go A boolean to remove non-significant results in the results.
significant_GO_module_table <- function(GO_analysis_data, sig_test_threshold = 2/3,
                                        adj.pvalue = 0.05, remove_go = TRUE){
    go_module_summary <- summarize_go_module_analysis(GO_analysis_data = GO_analysis_data,
                                                      GO_net_threshold = 1,
                                                      GO_net_test = "allDetected",
                                                      sig_test_threshold = sig_test_threshold,
                                                      adj.pvalue = adj.pvalue, remove_go = remove_go)
    go_results <- go_module_summary[["p_val_summary"]]

    go_results$module_sig_color <- ifelse(go_results$module_sig, ifelse(go_results$Module_mean_FC > 0, "Brown", "Cyan"), "")
    go_results$go_term_sig_color <- ifelse(go_results$go_term_sig, ifelse(go_results$GO_Term_mean_FC > 0, "Brown", "Cyan"), "")
    go_results$significant_module_terms_color <- ifelse(go_results$significant_module_terms, ifelse(go_results$GO_Module_mean_FC > 0, "Brown", "Cyan"), "")

    DT::datatable(go_results,
                  options = list(
                      columnDefs = list(
                                        list(visible = FALSE, targets = c(
                                            "Module_adj_pvalue", "allDetected_adj_pvalue",
                                            "allModule_adj_pvalue", "allSameGOnet_adj_pvalue",
                                            "module_sig_color", "module_sig", "go_term_sig",
                                            "significant_module_terms", "go_term_sig_color",
                                            "significant_module_terms_color", "GO_Term_adj_pvalue"))
                                        )
                                )) %>%
                        formatRound(columns = c("GO_Module_mean_FC", "Module_mean_FC", "GO_Term_mean_FC"), digits = 4) %>%
                        formatStyle(columns = c("GO_Module_mean_FC", "Module_mean_FC", "GO_Term_mean_FC"),
                                  valueColumns = c("significant_module_terms_color", "module_sig_color","go_term_sig_color"),
                                  backgroundColor = JS("value"))
}

#'@export
#'@title GO module results violin plot
#'Creates a violin plot with the significant GO terms.
#'@param GO_analysis_data The GO module results object.
#'@param sig_test_threshold The percentage of tests that should be significant to report.
#'@param sig_test A vector that indicates the tests where the threshold will be applied.
#' One or many of: `GO_module`, `module` and `GO_network`.
#'@param adj.pvalue The adjusted p-value to report a test as significant.
#'@param remove_go A boolean to remove non-significant results in the results.
significant_violin_plot <- function(GO_analysis_data,
                                    sig_test_threshold = 2/3,
                                    sig_test = c("GO_module", "module", "GO_network"), adj.pvalue = 0.05,
                                    remove_go = TRUE, univariate_sig){
    go_module_summary <- summarize_go_module_analysis(GO_analysis_data = GO_analysis_data,
                                                      GO_net_threshold = 1, GO_net_test = "allDetected",
                                                      sig_test_threshold = sig_test_threshold, sig_test = sig_test,
                                                      adj.pvalue = adj.pvalue, remove_go = remove_go)
    plot_data <- do.call(rbind, go_module_summary[["data_summary"]])
    if(dim(plot_data)[1] == 0){
        #stop("No significant module terms were found, you may try reducing the thresholds")
        return(NULL)
    }
    plot_data <- apply(plot_data, 1, function(term){
        data.frame(contrast = term["contrast"], module = term["module"],
                    test = term["test"], term_id = term["term_id"],
                    term_description = term["term_description"],
                    mean_fc = term["mean_fc"], statistic = term["statistic"],
                    p.value = term["p.value"], regulated = term["regulated"],
                    adj.pvalue = term["adj.p.value"], type = term["type"],
                    data_fc = strsplit(term["data_fc"], split = ";")[[1]],
                    data_names = strsplit(term["data_names"], split = ";")[[1]],
                    row.names = NULL, significant = term["significant_num"])
    })
    plot_data <- do.call(rbind, plot_data)

    plot_data <- plot_data[!is.na(plot_data$data_fc) & !plot_data$data_fc == "NA",]

    if(!missing(univariate_sig)){

        univariate_sig_list <- univariate_sig$adj.P.Val <= 0.05
        names(univariate_sig_list) <- rownames(univariate_sig)

        plot_data$univariate_significant <- univariate_sig_list[plot_data$data_names]

        plot_data$color_type <- sapply(seq_len(nrow(plot_data)), function(x){
            if(is.na(plot_data$univariate_significant[x])){
                return(plot_data$type[x])
            } else if(plot_data$univariate_significant[x]){
                return("Significant Protein")
            } else{
                return(plot_data$type[x])
            }
        })
        color <- "color_type"
    } else {
        color <- "type"
    }
    plot_data$significant <- factor(plot_data$significant, levels = c("0", "1", "2", "3"),
                                    labels = c("No Sig.", "Sig.","2 Sig.","3 Sig."))
    plot_data$significant <- paste(plot_data$significant, plot_data$regulated)

    plots_violin <- lapply(unique(plot_data$term_id), function(term){
        dt_term <- plot_data[plot_data$term_id == term,]
        dt_term$data_fc <- as.numeric(dt_term$data_fc)
        cols <- c(
              "GO Term"   = "#00798c",
              "GO Term Module"    = "#d1495b",
              "Module" = "#edae49",
              "Significant Protein"   = "black"
            )
        shapes <- c(
              "GO Term"   = 19,
              "GO Term Module"    = 19,
              "Module" = 19,
              "Significant Protein"  = 17
            )
        sizes <- c(
              "GO Term"   = 1,
              "GO Term Module" = 1,
              "Module" = 1,
              "Significant Protein" = 3
            )

        #ggplot(dt_term) + geom_violin(aes(x = type, y = as.numeric(data_fc), fill = type), alpha = 0.5) +
        ggpubr::ggviolin(dt_term, x = "type", y = "data_fc", color = "type", alpha = 1) +
            geom_point(aes(x= type, y = as.numeric(data_fc), color = .data[[color]], shape = .data[[color]], size = .data[[color]], alpha = 1),
                       position = position_jitter(height = 0, seed = 123)) +
            facet_grid(cols = vars(module)) + geom_hline(yintercept = 0) +
            scale_color_manual(values = cols, aesthetics = "color") +
            scale_shape_manual(values = shapes) +
            scale_size_manual(values = sizes) +
            ggtitle(label = paste(term, unique(dt_term$term_description))) + guides(alpha = "none") +
            ylab("Fold Change distribution (log2)") + xlab(NULL) + theme(legend.title = element_blank()) +
            geom_text(aes(y = max(as.numeric(data_fc)) + 0.2, label = significant)) + guides(shape="none", size="none")
    })
    plots_violin
}

#'@export
#'@title GO module results distribution plot
#'@description Creates a fold-change distribution plot with the PPI module analysis results and univariate results.
#'@param GO_analysis_data The GO module results object.
#'@param univariate_results A data frame with rownames as the data identifiers (uniprots),
#'a column with name log2FC with the log2 fold-changes and a column with name
#'adj.P.Val with the resulting p-values.
#'@param sig_test_threshold The percentage of tests that should be significant to report.
#'@param sig_test A vector that indicates the tests where the threshold will be applied.
#' One or many of: `GO_module`, `module` and `GO_network`.
#'@param adj.pvalue The adjusted p-value to report a test as significant.
#'@param remove_go A boolean to remove non-significant results in the results.
#'@param test_plot The fold-change distribution of which data will be plotted.
fc_distribution <- function(module_analysis_results, univariate_results,
                         sig_test_threshold = 2/3, sig_test = c("GO_module", "module", "GO_network"),
                         test_plot = c("GO_Module_data", "Module_data", "GO_data", "Univariate")){
    summarized_res <- lapply(module_analysis_results, function(ctrs_res){
        summarize_go_module_analysis(ctrs_res,
                                     GO_net_threshold = 1, GO_net_test = "allDetected",
                                     sig_test_threshold = sig_test_threshold, sig_test = sig_test,
                                     adj.pvalue = 0.05, remove_go = TRUE)
    })

    sig_prots <- lapply(seq_along(summarized_res), function(ctrs_res_id){
        ctrs_res <- summarized_res[[ctrs_res_id]]
        prot_res <- lapply(names(ctrs_res$data_summary), function(dt_res_id){
            dt_res <- ctrs_res$data_summary[[dt_res_id]]
            unis <- unique(unlist(strsplit(dt_res$data_names[dt_res$significant],split = ";")))
            if(is.null(unis)){return(NULL)}
            data.frame("sig_prots" = unis, "type" = dt_res_id)
        })
        prot_res <- do.call(rbind, prot_res)
        sars_ctrs <- univariate_results[[ctrs_res_id]]
        prot_res$prot_fc <- unlist(sapply(prot_res$sig_prots, function(prot){
            sars_ctrs$logFC[rownames(sars_ctrs) == prot]
        }))

        rbind(prot_res, data.frame("sig_prots" = rownames(sars_ctrs)[sars_ctrs$adj.P.Val <= 0.05],
                                   "type" = "Univariate",
                                   "prot_fc" = sars_ctrs$logFC[sars_ctrs$adj.P.Val <= 0.05]))
    })
    names(sig_prots) <- names(summarized_res)
    lapply(seq_along(sig_prots), function(fc_data_id){
        fc_data <- sig_prots[[fc_data_id]]
        fc_data <- fc_data[fc_data$type %in% test_plot,]
        # ggplot(fc_data) + geom_histogram(aes(x = abs(prot_fc), fill = type, alpha = 0.8), binwidth = 0.1, position = "identity") +
        #     theme_minimal() + ggtitle(names(sig_prots)[fc_data_id])
        ggplot(fc_data) + geom_boxplot(aes(x = type, y = abs(prot_fc), fill = type, alpha = 0.8), binwidth = 0.1, position = "identity") +
            theme_minimal() + ggtitle(names(sig_prots)[fc_data_id])
    })
}

#'@export
#'@title GO module results violin plots for each module plot
#'@description Creates a violin plot with the significant GO terms for each module.
#'@param GO_analysis_data The GO module results object.
#'@param adj.pvalue The adjusted p-value to report a test as significant.
#'@param remove_go A boolean to remove non-significant results in the results.
significant_module_violin_plot <- function(GO_analysis_data, adj.pvalue = 0.05,
                                            remove_go = TRUE){
    go_module_summary <- summarize_go_module_analysis(GO_analysis_data = GO_analysis_data,
                                                      GO_net_threshold = 1,
                                                      GO_net_test = "allDetected",
                                                      sig_test_threshold = 1,
                                                      sig_test = c("GO_module"),
                                                      adj.pvalue = adj.pvalue, remove_go = remove_go)
    plot_data <-  go_module_summary[["data_summary"]]$GO_Module_data
    # GO_module_data <- GO_analysis_data$
    if(dim(plot_data)[1] == 0){
        #stop("No significant module terms were found, you may try reducing the thresholds")
        return(NULL)
    }
    plot_data <- apply(plot_data, 1, function(term){
        data.frame(contrast = term["contrast"], module = term["module"],
                    test = term["test"], term_id = term["term_id"],
                    term_description = term["term_description"],
                    mean_fc = term["mean_fc"], statistic = term["statistic"],
                    p.value = term["p.value"], regulated = term["regulated"],
                    adj.pvalue = term["adj.p.value"], type = term["type"],
                    data_fc = strsplit(term["data_fc"], split = ";")[[1]],
                    data_names = strsplit(term["data_names"], split = ";")[[1]],
                    row.names = NULL, significant = term["significant_num"])
    })
    plot_data <- do.call(rbind, plot_data)

    plot_data <- plot_data[!is.na(plot_data$data_fc) & !plot_data$data_fc == "NA",]

    plot_data$significant <- factor(plot_data$significant, levels = c("0", "1", "2", "3"),
                                    labels = c("No Sig.", "Sig.","2 Sig.","3 Sig."))

    plots_violin <- lapply(unique(plot_data$module), function(module){
        dt_term <- plot_data[plot_data$module == module,]
        dt_term$data_fc <- as.numeric(dt_term$data_fc)

        ggplot(dt_term) +
            geom_boxplot(aes(x=data_fc, y=term_description, fill=log10(as.numeric(adj.pvalue)))) +
            geom_vline(xintercept = 0) +
            theme_minimal() +
            scale_fill_viridis_c(name = "log10(Adj. p-value)", option = "magma",
                                 limits = c(min(log10(as.numeric(dt_term$adj.pvalue))), 0))+
            ggtitle(label = paste("Module", unique(module))) +
            theme(legend.position="bottom")

    })
    plots_violin
}

#'@export
#'@title GO module networks
#'@description Creates a GO module network with the results
#'@param go_analysis_data The GO analysis object
#'@param significant Boolean that indicates if only significant GO will be plot in the network
#'@param ontology The ontology from which the network will be created
#'@param adj.p.value The threshold of significance for filtering if significant is TRUE
module_go_term_network <- function(go_analysis_data, significant, ontology = "bp", adj.p.value = 0.05){
    igraph_go <- AnnotationDbi::makeGOGraph(ont = ontology)
    igraph_go <- graph_from_graphnel(igraph_go)

    lapply(go_analysis_data, function(ctrs){
        module_num <- unique(ctrs$GO_module_results$allDetected$module)
        found_modules <- lapply(module_num, function(module){
            data_found <- ctrs$GO_module_results$allDetected[ctrs$GO_module_results$allDetected$module == module,]

            data_found <- data_found[data_found$term_id %in% names(V(igraph_go)),]
            if(significant){
                data_found <- data_found[data_found$adj.p.value <= adj.p.value,]
            }

            terms_found <- data_found$term_id
            if(nrow(data_found) == 0){return(NULL)}
            prot_in_go <- strsplit(data_found$data_names , ";")
            prot_in_module <- strsplit(ctrs$module_results$data_names[ctrs$module_results$module == module], split = ";")[[1]]

            percentage_in_module <- sapply(prot_in_go, length)/length(prot_in_module)

            filtered_graph <- subgraph(igraph_go, vids = terms_found)
            filtered_graph <- set.vertex.attribute(graph = filtered_graph, name = "adj.P.Value",
                                 index = terms_found, value = data_found$adj.p.value)
            filtered_graph <- set.vertex.attribute(graph = filtered_graph, name = "mean_fc",
                                 index = terms_found, value = data_found$mean_fc)
            filtered_graph <- set.vertex.attribute(graph = filtered_graph, name = "description",
                                 index = terms_found, value = data_found$term_description)
            filtered_graph <- set.vertex.attribute(graph = filtered_graph, name = "coverage_in_module",
                                 index = terms_found, value = percentage_in_module)


        })
        names(found_modules) <- unique(module_num)
        found_modules[!sapply(found_modules, length) == 0]
    })
}

#'@export
results_plot <- function(module_analysis_results, univariate_results, output_dir){

    pdf(paste0(output_dir, "venn_diagram_GO_univariant_PPI_all_bg.pdf"))
    for(x in seq_along(module_analysis_results)){
        ctrs_results <- module_analysis_results[[x]]

        univ_res_ordered <- univariate_results[[x]][order(univariate_results[[x]]$adj.P.Val),]
        if(sum(univ_res_ordered$adj.P.Val <= 0.05, na.rm = TRUE) > 200){
            enrich_unis <- rownames(univ_res_ordered)[univ_res_ordered$adj.P.Val <= 0.05]
        } else if((sig_p_val <- sum(univ_res_ordered$P.Value <= 0.05, na.rm = TRUE)) > 100 &
                  (sig_p_val/nrow(univ_res_ordered)) < 0.2){
            enrich_unis <- rownames(univ_res_ordered)[univ_res_ordered$P.Value <= 0.05]
        } else{
            enrich_unis <- rownames(univ_res_ordered)[1:round(nrow(univ_res_ordered)*0.1, digits = 0)]
        }

        univariate_enrich <- gost(enrich_unis,
                                  organism = "hsapiens", correction_method = "gSCS",
                                  sources = "GO:BP")

        print(ggvenn(list("Univariate GO" = univariate_enrich$result$term_id,
                    "PPI GO" = ctrs_results$GO_module_results$allDetected$term_id[
                        ctrs_results$GO_module_results$allDetected$adj.p.value <= 0.05])) +
                  ggtitle(names(module_analysis_results)[[x]]) +
            theme(plot.title = element_text(hjust = 0.5)))
    }
    dev.off()

    module_analysis_results <- lapply(module_analysis_results, simplify_module_tests)
    for (i in seq_along(module_analysis_results)){
        contrs_results <- module_analysis_results[[i]]
        univariate_sig <- univariate_results[[i]]

        pdf(paste0(output_dir, "violin_plot_results_filtered",
                   names(module_analysis_results)[i], ".pdf"))
        print(significant_violin_plot(contrs_results,
                                      sig_test_threshold = 1, sig_test = "GO_module", adj.pvalue = 0.05,
                                      remove_go = TRUE, univariate_sig = univariate_sig))
        dev.off()
    }
    for (i in seq_along(module_analysis_results)){
        contrs_results <- module_analysis_results[[i]]
        pdf(paste0(output_dir, "violin_module_plot_results_",
                   names(module_analysis_results)[i], ".pdf"))
        print(significant_module_violin_plot(contrs_results, adj.pvalue = 0.05, remove_go = TRUE))
        dev.off()
    }

    dt_workbook <- createWorkbook()
    for(x in seq_along(module_analysis_results)){
        if(x == 1){
            append <- FALSE
        } else{
            append <- TRUE
        }
        dt <- module_analysis_results[[x]]$GO_module_results$allDetected
        if(dim(dt)[1] == 0){next}
        addWorksheet(dt_workbook, sheetName = names(module_analysis_results)[x])
        setColWidths(dt_workbook, sheet = names(module_analysis_results)[x], cols = 5, widths = "auto")
        writeData(dt_workbook, sheet = names(module_analysis_results)[x], x = dt,
                  startCol = 1, startRow = 1, colNames = TRUE, rowNames = FALSE)
    }
    saveWorkbook(dt_workbook,
                 file = paste0(output_dir, "Sars_CoV_PPI_results.xlsx"),
                 overwrite = TRUE)

}
