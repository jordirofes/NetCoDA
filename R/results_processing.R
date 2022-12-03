#'@export
#'@title GO term simplification
#'@description Filters the list of significant GO for each module by creating a GO hierachy network
#'and keeping all leaf nodes (unspecific) or root nodes (specific).
#'@param GO_analysis_data The GO module results object.
#'@param ontology The ontology used in the analysis: bp, cc or mf.
#'@param go_type The type of GO to keep: `specific` or `general`.
#'@importFrom igraph graph_from_graphnel
#'@importFrom AnnotationDbi makeGOGraph
simplify_module_tests <- function(GO_analysis_data, ontology = "bp", go_type = "specific"){
    switch(go_type,
           "specific" = {go_type <- "in"},
           "general" = {go_type <- "out"})
    go_network <- makeGOGraph(ontology)
    go_network <- graph_from_graphnel(go_network)
    go_module_data <- GO_analysis_data$GO_module_results[GO_analysis_data$GO_module_results$adj.p.value <= 0.05,]

    go_module_data <- lapply(unique(go_module_data$module), function(module){
        module_data <- go_module_data[go_module_data$module == module,]
        specific_go <- .simplify_go_vector(go_vector = module_data$term_id, ontology = ontology,
                           go_type = go_type, go_network = go_network)
        module_data[module_data$term_id %in% specific_go]
    })
    go_module_data <- do.call(rbind, go_module_data)
    GO_analysis_data$GO_module_results <- go_module_data
    GO_analysis_data
}

#'@importFrom igraph V graph_from_graphnel subgraph degree
#'@importFrom AnnotationDbi makeGOGraph
.simplify_go_vector <- function(go_vector, ontology, go_type, go_network){
    if(missing(go_network)){
        go_network <- makeGOGraph(ontology)
        go_network <- graph_from_graphnel(go_network)
    }
    go_vector <- go_vector[go_vector %in% names(V(go_network))]
    filtered_graph <- subgraph(go_network, vids = go_vector)
    degree_dist <- degree(filtered_graph, mode = go_type)
    names(degree_dist)[degree_dist == min(degree_dist)]
}

#'@export
contrast_results_summary <- function(contrast_tests){
    contrast_tests$goModuleResults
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
