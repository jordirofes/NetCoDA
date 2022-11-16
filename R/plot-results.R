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
    go_module_data <- GO_analysis_data$GO_module_results[GO_analysis_data$GO_module_results$adj.p.value <= 0.05,]

    go_module_data <- lapply(unique(go_module_data$module), function(module){
        module_data <- go_module_data[go_module_data$module == module,]
        specific_go <- simplify_go_vector(go_vector = module_data$term_id, ontology = ontology,
                           go_type = go_type, go_network = go_network)
        module_data[module_data$term_id %in% specific_go]
    })
    go_module_data <- do.call(rbind, go_module_data)
    GO_analysis_data$GO_module_results <- go_module_data
    GO_analysis_data
}

simplify_go_vector <- function(go_vector, ontology, go_type, go_network){
    if(missing(go_network)){
        go_network <- makeGOGraph(ontology)
        go_network <- graph_from_graphnel(go_network)
    }
    go_vector <- go_vector[go_vector %in% names(V(go_network))]
    filtered_graph <- subgraph(go_network, vids = go_vector)
    degree_dist <- degree(filtered_graph, mode = go_type)
    names(degree_dist)[degree_dist == 0]
}

summarize_go_module_analysis <- function(GO_analysis_data,
                                        sig_test_threshold = 2/3,
                                        sig_test = c("GO_module", "module", "GO_network"),
                                        adj.pvalue = 0.05,
                                        remove_go = TRUE){
    # Extract GO module results
    go_module_data <- GO_analysis_data[[2]]
    # If no significant data in GO was found return empty data frames
    if(dim(go_module_data)[1] == 0){
        return(list(data_summary = list(GO_Module_data = data.frame(),
                                                 Module_data = data.frame(),
                                                 GO_data = data.frame()),
                             p_val_summary = data.frame()))
    }
    # Adding GO module data to results
    go_module_data$type <- "GO Term Module"

    go_res <- go_module_data[,c("contrast", "module",
                                "term_id","term_description")]

    go_res$GO_Module_mean_FC <- go_module_data[,c("mean_fc")]
    go_res["GO_module_adj_pvalue"] <- go_module_data["adj.p.value"]

    # Duplicating module data for each GO in the module found
    module_data <- GO_analysis_data[[1]]
    module_data <- module_data[sapply(go_res$module, function(module_id){which(module_data$module == module_id)}),]
    module_data$term_id <- go_res$term_id
    module_data$term_description <- go_res$term_description
    module_data$type <- "Module"
    module_data$test <- "Module_Test"

    # Adding duplicated module data to GO module results
    go_res$Module_mean_FC <- module_data[,c("mean_fc")]
    go_res$Module_adj_pvalue <- module_data[,c("adj.p.value")]

    # Repeating the same two last steps for the full GO term data
    # Duplicating GO general data for each GO in the modules
    go_data <- GO_analysis_data[[3]]
    go_data <- go_data[sapply(go_res$term_id, function(term){which(go_data$term_id == term)}),]
    go_data$module <- go_res$module
    go_data$type <- "GO Term"

    # Adding GO data to final result matrix
    go_res$GO_Term_mean_FC <- go_data[,c("mean_fc")]
    go_res$GO_Term_adj_pvalue <- go_data[,c("adj.p.value")]

    go_module_sig <- data.frame("significant" = go_res$GO_module_adj_pvalue <= adj.pvalue,
                                "significant_num" = as.numeric(go_res$GO_module_adj_pvalue <= adj.pvalue))

    go_res$go_module_sig <- go_module_sig$significant

    # Calculating which GO to keep depending on thresholds and tests
    sig_res <- data.frame("module" = go_res$Module_adj_pvalue <= adj.pvalue,
                          "GO_module" = go_module_sig$significant,
                          "GO_network" = go_res$GO_Term_adj_pvalue <= adj.pvalue)
    significant_module_terms <- apply(sig_res[sig_test], 1, function(p_vals){
        sum(p_vals)/length(p_vals) >= sig_test_threshold
    })

    # Adding the final significant GO to keep in the final results matrix
    go_res$module_sig <- sig_res$module
    go_res$go_term_sig <- sig_res$GO_network
    go_res$significant_module_terms <- significant_module_terms
    go_res$significant_go_module_terms_num <- go_module_sig[["significant_num"]]

    # Adding the final significant GO to keep in each data frame
    module_data$significant <- sig_res$module
    module_data$significant_num <- as.numeric(sig_res$module)

    go_data$significant <- sig_res$GO_network
    go_data$significant_num <- as.numeric(sig_res$GO_network)

    go_module_data$significant <- go_module_sig[["significant"]]
    go_module_data$significant_num <- go_module_sig[["significant_num"]]

    # Return the whole data frames and optionally remove non-significant GO in the results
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
significant_violin_plot <- function(GO_analysis_data,
                                    sig_test_threshold = 2/3,
                                    sig_test = c("GO_module", "module", "GO_network"), adj.pvalue = 0.05,
                                    remove_go = TRUE, univariate_sig){
    go_module_summary <- summarize_go_module_analysis(GO_analysis_data = GO_analysis_data,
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
#'@param test_plot The fold-change distribution of which data will be plotted.
fc_distribution <- function(GO_analysis_data, univariate_results, ctrs_name,
                         test_plot = c("GO_module_results", "module_results", "GO_network_results", "Univariate")){
    summarized_res <- lapply(GO_analysis_data[1:3], function(test_dt){
        test_dt[test_dt$adj.p.value <= 0.05 & !is.na(test_dt$adj.p.value),]
    })

    sig_prots <- lapply(names(summarized_res), function(test_id){
        test_res <- summarized_res[[test_id]]
        unis <- unique(unlist(strsplit(test_res$data_names,split = ";")))
        if(is.null(unis)){return(NULL)}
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
uniprot_overlap_venn <- function(GO_analysis_data, univariate_results, ctrs_name){
    test_dt <- GO_analysis_data[[2]]
    test_dt <- test_dt[test_dt$adj.p.value <= 0.05 & !is.na(test_dt$adj.p.value),]

    ppi_unis <- unique(unlist(strsplit(test_dt$data_names,split = ";")))

    univariate_uniprots <- rownames(univariate_results)[univariate_results$adj.P.Val <= 0.05]

    if(length(ppi_unis) == 0 & length(univariate_uniprots) == 0){return(NULL)}
    rotation_degree <- ifelse(length(univariate_uniprots) < length(ppi_unis), 180, 0)

    venn_plot <- VennDiagram::draw.pairwise.venn(area1 = length(univariate_uniprots), area2 =length(ppi_unis),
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

    set2 <- GO_analysis_data$GO_module_results$term_id[GO_analysis_data$GO_module_results$adj.p.value <= 0.05]
    if(length(set1) == 0 & length(set2) == 0){return(NULL)}
    rotation_degree <- ifelse(length(set1) < length(set2), 180, 0)


    venn_plot <- VennDiagram::draw.pairwise.venn(length(set1), length(set2), length(intersect(set1, set2)),
                                                 category = c("Univariate GOs", "PPI GOs"),
                                                 fill = c("indianred1", "steelblue1"),
                                                 ind = FALSE, lty = "blank", cat.pos = 12,
                                                 rotation.degree = rotation_degree)
    venn_plot <- as_ggplot(venn_plot)
    venn_plot + ggtitle(ctrs_name) +
              theme(plot.title = element_text(hjust = 0.5))
}



#'@export
#'@title GO module results violin plots for each module plot
#'@description Creates a violin plot with the significant GO terms for each module.
#'@param GO_analysis_data The GO module results object.
#'@param adj.pvalue The adjusted p-value to report a test as significant.
#'@param remove_go A boolean to remove non-significant results in the results.
significant_module_violin_plot <- function(GO_analysis_data, adj.pvalue = 0.05,
                                            remove_go = TRUE, sig_test_threshold = 1,
                                           sig_test = c("GO_module")){
    go_module_summary <- summarize_go_module_analysis(GO_analysis_data = GO_analysis_data,
                                                      sig_test_threshold = sig_test_threshold,
                                                      sig_test = sig_test,
                                                      adj.pvalue = adj.pvalue,
                                                      remove_go = remove_go)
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
module_go_term_network <- function(go_analysis_data, significant, ontology = "bp", adj.p.value = 0.05){
    igraph_go <- AnnotationDbi::makeGOGraph(ont = ontology)
    igraph_go <- graph_from_graphnel(igraph_go)

    lapply(go_analysis_data, function(ctrs){
        module_num <- unique(ctrs$GO_module_results$module)
        found_modules <- lapply(module_num, function(module){
            data_found <- ctrs$GO_module_results[ctrs$GO_module_results$module == module,]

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
results_plot <- function(module_analysis_results, univariate_results,
                         simplify_go = TRUE, univariate_comp = TRUE, output_dir){
    if(univariate_comp){
        pdf(paste0(output_dir, "venn_diagram_GO_ORA_PPI_all_bg.pdf"))
        for(x in seq_along(module_analysis_results)){
            ctrs_results <- module_analysis_results[[x]]
            univariate_dt <- univariate_results[[x]]

            print(go_overlap_venn(GO_analysis_data = ctrs_results,
                                  univariate_results = univariate_dt,
                                  ctrs_name = names(module_analysis_results)[x],
                                  enrich_test = "ora"))
        }
        dev.off()

        pdf(paste0(output_dir, "venn_diagram_GO_GSEA_PPI_all_bg.pdf"))
        for(x in seq_along(module_analysis_results)){
            ctrs_results <- module_analysis_results[[x]]
            univariate_dt <- univariate_results[[x]]

            print(go_overlap_venn(GO_analysis_data = ctrs_results,
                                  univariate_results = univariate_dt,
                                  ctrs_name = names(module_analysis_results)[x],
                                  enrich_test = "gsea"))
        }
        dev.off()

        pdf(paste0(output_dir, "venn_diagram_Uniprot_univariant_PPI_all_bg.pdf"))
        for(x in seq_along(module_analysis_results)){
            ctrs_results <- module_analysis_results[[x]]
            univariate_dt <- univariate_results[[x]]
            print(uniprot_overlap_venn(ctrs_results, univariate_dt, names(module_analysis_results)[x]))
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
        module_analysis_results <- lapply(module_analysis_results, simplify_module_tests)
    }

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
        dt <- module_analysis_results[[x]]$GO_module_results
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

#'@export
compare_ctrs_lollipop <- function(GO_analysis_data_list, adj.pvalue = 0.05,
                                  remove_go = TRUE, dt_colors = c("steelblue1", "indianred1")){
    go_module_summary <- lapply(GO_analysis_data_list, ProteoNet:::summarize_go_module_analysis,
                                sig_test_threshold = 1,
                                sig_test = c("GO_module"),
                                adj.pvalue = adj.pvalue, remove_go = remove_go)
    plot_data <-  lapply(go_module_summary, function(x){
        x[["data_summary"]]$GO_Module_data
    })
    plot_data <- do.call(rbind, plot_data)
    plot_data$module_term <- paste(plot_data[["module"]], plot_data[["term_id"]], sep = "_")
    plot_data$module_term_description <-
        paste(plot_data[["module"]], plot_data[["term_description"]], sep = "_")
    # GO_module_data <- GO_analysis_data$
    if(dim(plot_data)[1] == 0){
        #stop("No significant module terms were found, you may try reducing the thresholds")
        return(NULL)
    }

    plot_data <- plot_data[!is.na(plot_data$data_fc) & !plot_data$data_fc == "NA",]
    plot_data$mean_fc <- as.numeric(plot_data$mean_fc)

    # Ordering the factor
    ctrs_dt <- lapply(unique(plot_data$contrast), function(x){
        ctrs_dt <- plot_data[plot_data$contrast == x,]
        ctrs_dt$module_term_description[order(ctrs_dt$mean_fc, decreasing = TRUE)]
    })
    names(ctrs_dt) <- unique(plot_data$contrast)


    if(length(ctrs_dt) == 0){return(NULL)}
    if(length(ctrs_dt) == 1){
        ctrs_dt[[2]] <- character(0)
        dt_colors[2] <- "white"
    }
    set_1 <- setdiff(ctrs_dt[[2]], ctrs_dt[[1]])
    set_2 <- setdiff(ctrs_dt[[1]], ctrs_dt[[2]])
    set_intersect <- intersect(ctrs_dt[[1]], ctrs_dt[[2]])
    # Vector of GO terms ordered for plotting
    ordered_dt <- c(set_1, set_2, set_intersect)
    # Factor of ordered GO terms
    plot_data$module_term_description <- factor(plot_data$module_term_description, levels = ordered_dt, ordered = TRUE)

    p_d <- ggplot(plot_data, aes(x = mean_fc, y = module_term_description)) +
        geom_point(aes(color = contrast), size = 8) +
        geom_segment(aes(x = 0, xend = mean_fc,
                         y = module_term_description,
                         yend = module_term_description,
                         color = contrast), alpha = 0.9, size = 1.5) +
        geom_vline(xintercept = 0) +
        geom_text(aes(x = mean_fc, y = module_term_description,
                      label = round(mean_fc, 1)), color = "white", size = 3.25) +
        theme_minimal() +
        theme(legend.position="bottom",
              plot.title = element_text(hjust = 0.5), axis.text.y.left = element_text(margin = margin(t = 100, b = 100, r = 10, l = 10))) +
        xlab("Mean log2 Fold-Change") +
        ylab("Module Term Description") + scale_color_manual(name = "Contrasts", labels = unique(plot_data$contrast), values = dt_colors)

    venn_dt <- lapply(unique(plot_data$contrast), function(x){plot_data$module_term_description[plot_data$contrast == x]})
    names(venn_dt) <- unique(plot_data$contrast)
    rotation_degree <- ifelse(length(set_1) < length(set_2), 180, 0)
    venn_plot <- VennDiagram::draw.pairwise.venn(area1 = length(ctrs_dt[[2]]), area2 = length(ctrs_dt[[1]]),
                                                 cross.area = length(set_intersect), fill = dt_colors, lty = "blank",
                                                 cex = 0, label.col = c(dt_colors[1], "thistle", dt_colors[2]),
                                                 rotation.degree = rotation_degree, ind = FALSE)
    plot_grid(p_d, plot_grid(venn_plot, nrow = 8, ncol = 1), rel_widths = c(7, 1))
}

#'@export
compare_contrasts_plot <- function(GO_contrast_list, contrast_list, output_dir, output_name = "compared_contrasts_lollipop.pdf",
                                   simplify_go = TRUE, combine_pdf = FALSE, ...){
    if(!all(sapply(contrast_list, length) == 2)){stop("All elements from the contrast list must be of length 2")}

    contrast_vals <- unlist(contrast_list)
    if(any(is.na(contrast_vals))){stop("NA values detected in the contrast list")}

    if(is.numeric(contrast_vals)){
        if(any(contrast_vals <= 0) | contrast_vals > length(GO_contrast_list)){stop("Invalid contrast index")}
    } else{
        if(!all(contrast_vals %in% names(GO_contrast_list))){stop("Invalid contrast names")}
    }

    if(simplify_go){
        GO_contrast_list <- lapply(GO_contrast_list, simplify_module_tests)
    }
    for(contrast_vec in contrast_list){
        GO_contrast_dt <- GO_contrast_list[contrast_vec]
        term_num <- length(unique(unlist(sapply(GO_contrast_dt, function(x){x$GO_module_results$term_id}))))
        if(term_num < 20){
            plot_size <- 7
        } else if(term_num >= 20 & term_num <= 100){
            plot_size <- 15
        } else{
            plot_size <- 50
        }
        pdf(paste0(output_dir, paste0(names(GO_contrast_dt), collapse = "_"), "_", output_name),
            width = plot_size, height = plot_size)
        print(compare_ctrs_lollipop(GO_contrast_dt, ...))
        dev.off()
    }
    if(combine_pdf){
        created_files <- list.files(output_dir, pattern = output_name, full.names = TRUE)
        qpdf::pdf_combine(created_files,
                          output = paste0(output_dir, output_name))
        unlink(created_files)
    }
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
                simplified_go <- ProteoNet:::simplify_go_vector(go_vector = gse_results$ID,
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


