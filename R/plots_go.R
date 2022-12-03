#'@export
#'@title GO module results table
#'@description Creates a html table with the fold-change of the modules, go_modules and
#'go_network and marks them if they are up or down-regulated
#'@param GO_analysis_data The GO module results object.
#'@param sig_test_threshold The percentage of tests that should be significant to report.
#'@param adj.pvalue The adjusted p-value to report a test as significant.
#'@param remove_go A boolean to remove non-significant results in the results.
#'@importFrom DT datatable formatRound formatStyle
significant_GO_module_table <- function(GO_analysis_data){
    go_results <- GO_analysis_data[["p_val_summary"]]

    go_results$module_sig_color <- ifelse(go_results$module_sig, ifelse(go_results$Module_mean_FC > 0, "Brown", "Cyan"), "")
    go_results$go_term_sig_color <- ifelse(go_results$go_term_sig, ifelse(go_results$GO_Term_mean_FC > 0, "Brown", "Cyan"), "")
    go_results$significant_module_terms_color <- ifelse(go_results$significant_module_terms, ifelse(go_results$GO_Module_mean_FC > 0, "Brown", "Cyan"), "")

    datatable(go_results,
                  options = list(
                      columnDefs = list(
                                        list(visible = FALSE, targets = c(
                                            "Module_adj_pvalue", "GO_module_adj_pvalue",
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
#'@importFrom ggpubr ggviolin
#'@importFrom ggplot2 xlab ylab theme_minimal theme geom_errorbar geom_point geom_text geom_hline
#'@importFrom ggplot2 facet_grid scale_color_manual scale_shape_manual scale_size_manual ggtitle guides

significant_violin_plot <- function(GO_analysis_data, univariate_sig){

    plot_data <- do.call(rbind, GO_analysis_data[["data_summary"]])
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
              "GO Term" = 19,
              "GO Term Module" = 19,
              "Module" = 19,
              "Significant Protein" = 17
            )
        sizes <- c(
              "GO Term" = 1,
              "GO Term Module" = 1,
              "Module" = 1,
              "Significant Protein" = 3
            )

        #ggplot(dt_term) + geom_violin(aes(x = type, y = as.numeric(data_fc), fill = type), alpha = 0.5) +
        ggviolin(dt_term, x = "type", y = "data_fc", color = "type", alpha = 1) +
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
#'@title GO module results violin plots for each module plot
#'@description Creates a violin plot with the significant GO terms for each module.
#'@param GO_analysis_data The GO module results object.
#'@param adj.pvalue The adjusted p-value to report a test as significant.
#'@param remove_go A boolean to remove non-significant results in the results.
#'@importFrom ggplot2 theme_minimal theme geom_boxplot geom_point geom_text geom_vline ggtitle

significant_module_violin_plot <- function(GO_analysis_data){
    # go_module_summary <- summarize_go_module_analysis(GO_analysis_data = GO_analysis_data,
    #                                                   sig_test_threshold = sig_test_threshold,
    #                                                   sig_test = sig_test,
    #                                                   adj.pvalue = adj.pvalue,
    #                                                   remove_go = remove_go)
    plot_data <-  GO_analysis_data[["data_summary"]]$GO_Module_data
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
            geom_boxplot(aes(x=data_fc, y=term_description)) +
            geom_vline(xintercept = 0) +
            theme_minimal() +
            # scale_fill_viridis_c(name = "log10(Adj. p-value)", option = "magma",
            #                      limits = c(min(log10(as.numeric(dt_term$adj.pvalue))), 0))+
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
#'@importFrom AnnotationDbi makeGOGraph
#'@importFrom igraph graph_from_graphnel subgraph set.vertex.attribute
module_go_term_network <- function(go_analysis_data, significant, ontology = "bp", adj.p.value = 0.05){
    igraph_go <- AnnotationDbi::makeGOGraph(ont = ontology)
    igraph_go <- graph_from_graphnel(igraph_go)

    lapply(go_analysis_data, function(ctrs){
        module_num <- unique(ctrs$data_sumamry$GO_Module_data$module)
        found_modules <- lapply(module_num, function(module){
            data_found <- ctrs$data_sumamry$GO_Module_data[ctrs$data_sumamry$GO_Module_data$module == module,]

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
