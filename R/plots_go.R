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

significant_violin_plot <- function(ctrsResults, univariateResults, p.val.threshold = 0.05){

    plot_data <- .summarize_test_data(ctrsResults)

    if(is.null(plot_data)){
        #stop("No significant module terms were found, you may try reducing the thresholds")
        return(NULL)
    }
    plot_data <- apply(plot_data, 1, function(term){
        data.frame(contrastName = term["contrastName"], moduleID = term["moduleID"],
                    termID = term["termID"],
                    termDescription = term["termDescription"],
                    regulated = term["regulated"],
                    adj.p.value = term["adj.p.value"], type = term["type"],
                    proteinIDs = strsplit(term["proteinIDs"], split = "/")[[1]],
                    row.names = NULL)
    })
    plot_data <- do.call(rbind, plot_data)
    plot_data$significant <- as.numeric(plot_data$adj.p.value) <= p.val.threshold
    plot_data$proteinFC <- ctrsResults@foldChanges[plot_data$proteinIDs]
    plot_data <- plot_data[!is.na(plot_data$proteinFC) & !plot_data$proteinFC == "NA",]

    if(!missing(univariateResults)){
        univariate_sig_list <- as.numeric(univariateResults$adj.P.Val) <= p.val.threshold
        names(univariate_sig_list) <- rownames(univariateResults)

        plot_data$univariate_significant <- univariate_sig_list[plot_data$proteinIDs]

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
    plot_data$significant <- factor(plot_data$significant, levels = c(FALSE, TRUE),
                                    labels = c("Not Sig.", "Sig."))
    plot_data$significant <- paste(plot_data$significant, plot_data$regulated)

    plots_violin <- lapply(unique(plot_data$termID), function(term){
        dt_term <- plot_data[plot_data$termID == term,]
        dt_term$proteinFC <- as.numeric(dt_term$proteinFC)
        cols <- c(
              "Term"   = "#00798c",
              "Module Term"    = "#d1495b",
              "Module" = "#edae49",
              "Significant Protein"   = "black"
            )
        shapes <- c(
              "Term" = 19,
              "Module Term" = 19,
              "Module" = 19,
              "Significant Protein" = 17
            )
        sizes <- c(
              "Term" = 1,
              "Module Term" = 1,
              "Module" = 1,
              "Significant Protein" = 3
            )

        ggviolin(dt_term, x = "type", y = "proteinFC", color = "type", alpha = 1) +
            geom_point(aes(x= type, y = as.numeric(proteinFC), color = .data[[color]], shape = .data[[color]], size = .data[[color]], alpha = 1),
                       position = position_jitter(height = 0, seed = 123)) +
            facet_grid(cols = vars(moduleID)) + geom_hline(yintercept = 0) +
            scale_color_manual(values = cols, aesthetics = "color") +
            scale_shape_manual(values = shapes) +
            scale_size_manual(values = sizes) +
            ggtitle(label = paste(term, unique(dt_term$termDescription))) + guides(alpha = "none") +
            ylab("Fold Change distribution (log2)") + xlab(NULL) + theme(legend.title = element_blank()) +
            geom_text(aes(y = max(as.numeric(proteinFC)) + 0.2, label = significant)) + guides(shape="none", size="none")
    })
    plots_violin
}

.summarize_test_data <- function(ctrsResults){
    contrast_summary <- contrastSummary(ctrsResults)
    contrast_tests <- contrastTests(ctrsResults)

    if(nrow(contrast_summary) == 0){return(NULL)}

    module_dict <- seq_len(nrow(contrast_tests$moduleResults))
    names(module_dict) <- contrast_tests$moduleResults$moduleID

    term_dict <- seq_len(nrow(contrast_tests$termResults))
    names(term_dict) <- contrast_tests$termResults$termID

    plot_data <- contrast_summary[c("contrastName", "moduleID", "termSource", "termID", "termDescription", "proteinIDs")]
    plot_data$type <- "Module Term"
    plot_data[c("regulated", "adj.p.value")] <- contrast_summary[c("ModuleTerm.regulated", "ModuleTerm.adj.p.value")]

    module_data <- contrast_tests$moduleResults[module_dict[contrast_summary$moduleID], c("contrastName", "moduleID", "proteinIDs", "regulated", "adj.p.value")]
    module_data[c("termSource", "termID", "termDescription")] <- contrast_summary[c("termSource", "termID", "termDescription")]
    module_data$type <- "Module"

    term_data <- contrast_tests$termResults[term_dict[contrast_summary$termID], c("contrastName", "termSource", "termID", "termDescription", "proteinIDs", "regulated", "adj.p.value")]
    term_data[c("moduleID")] <- contrast_summary[c("moduleID")]
    term_data$type <- "Term"

    rbind(plot_data, module_data, term_data)
}

#'@export
#'@title GO module results violin plots for each module plot
#'@description Creates a violin plot with the significant GO terms for each module.
#'@param GO_analysis_data The GO module results object.
#'@param adj.pvalue The adjusted p-value to report a test as significant.
#'@param remove_go A boolean to remove non-significant results in the results.
#'@importFrom ggplot2 theme_minimal theme geom_boxplot geom_point geom_text geom_vline ggtitle

significant_module_violin_plot <- function(ctrsResults){
    plot_data <-  contrastSummary(ctrsResults)
    if(dim(plot_data)[1] == 0){
        #stop("No significant module terms were found, you may try reducing the thresholds")
        return(NULL)
    }
    plot_data <- apply(plot_data, 1, function(term){
        data.frame(contrastName = term["contrastName"],
                    moduleID = term["moduleID"], termID = term["termID"],
                    termDescription = term["termDescription"],
                    regulated = term["ModuleTerm.regulated"],
                    adj.p.value = term["ModuleTerm.adj.p.value"],
                    proteinIDs = strsplit(term["proteinIDs"], split = "/")[[1]],
                    row.names = NULL, significant = term["ModuleTerm.isSig"],
                    significantModule = term["Module.isSig"])
    })
    plot_data <- do.call(rbind, plot_data)
    plot_data$proteinFC <- ctrsResults@foldChanges[plot_data$proteinIDs]

    plot_data <- plot_data[!is.na(plot_data$proteinFC) & !plot_data$proteinFC == "NA",]

    plot_data$significantModule <- factor(plot_data$significantModule,
                                        levels = c(FALSE, TRUE),
                                        labels = c("(Not Sig.)", "(Sig.)"))
    plot_data$significant <- factor(plot_data$significant, levels = c(FALSE, TRUE),
                                    labels = c("Not Sig.", "Sig."), ordered = TRUE)

    cols <- c(
        "Not Sig." = "#FBB4AE",
        "Sig."    = "#B3CDE3"
    )

    plots_violin <- lapply(unique(plot_data$moduleID), function(module){
        dt_term <- plot_data[plot_data$moduleID == module,]
        dt_term$proteinFC <- as.numeric(dt_term$proteinFC)

        ggplot(dt_term) +
            geom_boxplot(aes(x = proteinFC, y = termDescription, fill = significant)) +
            geom_vline(xintercept = 0) +
            theme_minimal() +
            scale_fill_manual(values = cols, aesthetics = "fill") +
            ggtitle(label = paste("Module", unique(dt_term$moduleID),
                                  unique(dt_term$significantModule))) +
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
            prot_in_go <- strsplit(data_found$data_names , "/")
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
#'@importFrom GOSemSim godata
#'@importFrom igraph graph_from_graphnel
#'@importFrom AnnotationDbi makeGOGraph
plot_module_go_dendograms <- function(object, ont, outputDir = "./", fileName = "network_plot", organism_db, rand_seed = 123){

    ont_obj <- object@enrichData@enrichSources
    ont_obj <- gsub(pattern = "^GO:", replacement = "", ont_obj)
    ont_obj <- tolower(ont_obj)

    if(!tolower(ont) %in% ont_obj){stop("The object must contain as enrichment sources BP, CC or MF.")}

    full_go_graph <- graph_from_graphnel(makeGOGraph(ont = tolower(ont_obj)))
    go_dt <- godata(OrgDb = organism_db, ont = tolower(ont_obj))

    ontology_list <- lapply(1:14, function(go_lev) {
        clusterProfiler:::getGOLevel(toupper(ont_obj), go_lev)
    })

    for(contrast_results in object@contrastList){
        pdf(paste0(outputDir, fileName, "_", make.names(contrastName(contrast_results)), ".pdf"))
        print(.module_go_networks(contrast_results = contrast_results, full_go_graph = full_go_graph,
                                  ontology_list = ontology_list, ont_obj = ont_obj, rand_seed = rand_seed))

        dev.off()
    }
}

.module_go_networks <- function(contrast_results, full_go_graph, ontology_list, ont_obj, rand_seed){

    contrast_summary <- contrast_results@contrastSummary
    module_ids <- unique(contrast_summary$moduleID)
    module_go_data <- lapply(module_ids, function(module_id){
        contrast_summary[contrast_summary$moduleID %in% module_id,]
    })
    names(module_go_data) <- module_ids

    lapply(module_go_data, .module_go_network, full_go_graph = full_go_graph,
            ontology_list = ontology_list, ont_obj = ont_obj, rand_seed = rand_seed)
}

#'@importFrom igraph set_vertex_attr get.vertex.attribute
.module_go_network <- function(module_go_summary, full_go_graph, ontology_list, ont_obj, rand_seed, node_size_scale = 5){

    module_go_summary$ID <- module_go_summary$termID
    module_go_summary$min_go_level <- sapply(module_go_summary$termID, function(term){
        level_founds <- sapply(ontology_list, function(level){
            term %in% level
        })
        min(which(level_founds))
    })

    summary_filtered <- clusterProfiler:::simplify_internal(res = module_go_summary, cutoff = 0.6,
                                        by = "min_go_level", select_fun = min,
                                        measure = "Wang", ontology = tolower(ont_obj))
    middle_go <- module_go_summary$termID[module_go_summary$termID %in% summary_filtered$termID]

    # show_description <- middle_go
    go_graph <- subgraph(full_go_graph, module_go_summary$termID)

    out_degree <- degree(go_graph, mode = "out")
    in_degree <- degree(go_graph, mode = "in")

    inespecific_names <- names(out_degree[out_degree == min(out_degree)])
    specific_names <- names(in_degree[in_degree == min(in_degree)])
    show_description <- union(inespecific_names, specific_names)
    show_description <- union(show_description, middle_go)

    term_id <- names(inespecific_names)

    module_go_summary$termDescription <- paste0(module_go_summary$termDescription,
                          ifelse(module_go_summary$ModuleTerm.isSig, " *", ""))

    go_graph <- set_vertex_attr(go_graph, name = "out_degree", value = out_degree)
    go_graph <- set_vertex_attr(go_graph, name = "in_degree", value = in_degree)

    go_graph <- set_vertex_attr(go_graph, name = "termDescription",
                                index = module_go_summary$termID[module_go_summary$termID %in% show_description],
                                value = module_go_summary$termDescription[module_go_summary$termID %in% show_description])
    go_graph <- set_vertex_attr(go_graph, name = "moduleTermSig",
                                index = module_go_summary$termID,
                                value = module_go_summary$ModuleTerm.isSig)

    go_graph <- set_vertex_attr(go_graph, name = "meanFC",
                                index = module_go_summary$termID,
                                value = module_go_summary$ModuleTerm.meanFC)
    go_graph <- set_vertex_attr(go_graph, name = "termLevel",
                                index = module_go_summary$termID,
                                value = module_go_summary$min_go_level)
    go_graph <- set_vertex_attr(go_graph, name = "termID",
                                index = module_go_summary$termID,
                                value = module_go_summary$termID)
    module_term_regulated <- ifelse(get.vertex.attribute(go_graph, name = "meanFC") >= 0, "indianred2", "lightblue")
    description_color <- ifelse(get.vertex.attribute(go_graph, name = "meanFC") >= 0, "red", "blue")

    module_fc <- round(unique(module_go_summary$Module.meanFC), 4)
    module_id <- unique(module_go_summary$moduleID)
    module_sig <- ifelse(unique(module_go_summary$Module.isSig), "(Sig.)", "(Not Sig.)")
    legend_sizes <- unique(round(quantile(abs(get.vertex.attribute(go_graph, name = "meanFC")),
                                          c(0, 0.25, 0.5, 0.75, 1)), 3))
    set.seed(rand_seed)
    plot(go_graph, layout = layout_nicely,
         vertex.label = get.vertex.attribute(go_graph, name = "termDescription"),
         vertex.color = module_term_regulated,
         vertex.size = abs(get.vertex.attribute(go_graph, name = "meanFC"))*node_size_scale,
         vertex.label.cex = 0.45, edge.arrow.size = 0.6, label.color = module_term_regulated,
         vertex.label.color = description_color,
         main = paste0("Module ", module_id, " (Mean FC: ", module_fc, ") ", module_sig))
    legend(x = -1.5, y = -1.15, legend = c("Up-regulated", "Down-regulated"), fill = c("indianred2", "lightblue"))
    legend(x = -1.5, y = -0.95, legend = c("p-val < 0.05"), pch = "*")
    legend(x = -1.5, y = -0.32, legend = legend_sizes,
           pt.cex=legend_sizes*node_size_scale,col='black',pch=21, pt.bg='orange', title = "Abs. Mean fold-change", title.cex = 0.6)
    # plot(go_graph, layout = layout_nicely,
    #      vertex.label = get.vertex.attribute(go_graph, name = "termDescription"),
    #      vertex.color = node_colors,
    #      vertex.size=4, vertex.label.cex = 0.7, edge.arrow.size = 0.5)
}




