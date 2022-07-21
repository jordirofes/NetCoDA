#### FC distance PLOT ####

fc_diff_mat_calc <- function(fc_vec){
    # fc_diff <- lapply(seq_len(length(fc_dt)), function(x){
    fc_diff <- matrix(nrow = length(fc_vec), ncol = length(fc_vec))
    for(i in 1:nrow(fc_diff)){
        for(j in 1:nrow(fc_diff)){
            # if(j > i){next}
            if(j == i){fc_diff[i, j] <- 0}
            fc_diff[i, j] <- fc_vec[i] - fc_vec[j]
        }    
    }
    return(fc_diff)
    # })
}

calc_observed_fc_dist <- function(dt, distMatrix, max_dist, full_dt, class, type = "Experimental", id){
     
    std_dist <- lapply(1:max_dist, function(distance){
            dt_dist <- as.numeric(as.vector(dt[distMatrix == distance]))
            dt_dist <- dt_dist[!is.na(dt_dist)]
            if(full_dt){
                return(data.frame("FCdiff" = dt_dist,
                                "Class" = class,
                                "Type" = paste(class, type),
                                "Distance" = distance,
                                "Id" = paste0(type, class)))    
            } else{
                return(data.frame("MeanAbsFCdifference" = mean(abs(dt_dist)),
                                "StandardError" = sd(dt_dist)/sqrt(length(dt_dist)),
                                "Class" = class,
                                "Type" = paste(class, type),
                                "Distance" = distance,
                                "Id" = paste0(type, "_", id)))
            }
        })
    std_dist <- do.call(rbind, std_dist)
    return(std_dist)
}

calc_random_fc_dist <- function(dt, distMatrix, class, full_dt, max_dist, ntries){
     
    rep_idx <- replicate(n = ntries, expr = {
                sample(x = 1:nrow(distMatrix), 
                    size = nrow(dt), replace = FALSE)
    })
    # fc_dt <- bplapply(seq_len(ncol(rep_idx)), FUN = mean_fc_for_each_random_iteration, fc_pos_list = fc_pos_list,  
    #                   full_dt = full_dt,  max_dist = max_dist,  rep_idx = rep_idx, dt = dt, class = class)
    fc_dt <- lapply(seq_len(ncol(rep_idx)), function(id){
        message(id)
        rand_seq <- rep_idx[,id]
        calc_observed_fc_dist(dt = dt, distMatrix = distMatrix[rand_seq, rand_seq], 
                              max_dist = max_dist, full_dt = full_dt, 
                              class = class, type = "Random", id = id)
    })
    return(do.call(rbind, fc_dt))
}

calculate_fc_distance <- function(prot_data_fc, prot_data_info, distMatrix, max_dist, 
                                  ntries, random, full_dt, class){
    found_prots <- rownames(distMatrix) %in% prot_data_info

    observedMatrix <- distMatrix[found_prots, found_prots]
    prot_data_fc <- lapply(rownames(observedMatrix), function(x){prot_data_fc[prot_data_info == x,]})
    prot_data_fc <- as.data.frame(do.call(rbind, prot_data_fc))
    rownames(prot_data_fc) <- rownames(observedMatrix)
    
    # fc_diff <- fc_diff_mat_calc(fc_dt = prot_data_fc)

    ### Iterates along each group comparison
    fc_mean_dist <- lapply(seq_along(prot_data_fc), function(comp){
        class <- class[[comp]]
        dt <- fc_diff_mat_calc(fc_vec = prot_data_fc[,comp])
        ### Calculates the observed fold change distribution or statistics
        std_dist <- calc_observed_fc_dist(dt = dt, distMatrix = observedMatrix, 
                                          max_dist = max_dist, full_dt = full_dt, 
                                          class = class, type = "Experimental", 
                                          id = class)
        ### For each repetition searches the fold changes for each distance
        if(random){
            fc_dt <- calc_random_fc_dist(dt = dt, distMatrix = distMatrix, 
                                       class = class, full_dt = full_dt, 
                                       ntries = ntries, max_dist = max_dist)
            std_dist <- rbind(fc_dt, std_dist)
        }
        std_dist
    })
    return(do.call(rbind, fc_mean_dist))
}

fc_distance_plot <- function(mean_fc_dt, color = "Class", max_dist = 20, random, 
                             distribution = FALSE, violin = TRUE, palette = FALSE){
    plot_data <- subset(mean_fc_dt, as.numeric(Distance) <= max_dist)
    
    if(palette){
        if(length(unique(mean_fc_dt$Class)) <= 8){
            col_palette <- RColorBrewer::brewer.pal(n = length(unique(mean_fc_dt$Class)), name = "Dark2")
        } else if(length(unique(mean_fc_dt$Class)) > 8){
            warning("Not enough palette colors, using the defaults")    
            palette <- FALSE
        }    
    }
    
    if(random){
        col_palette_2 <- sapply(col_palette, FUN = function(x){
            col_fun <- colorRampPalette(colors = c(x, "white"))
            return(col_fun(4)[3])
        })
        col_paste <- paste(col_palette, col_palette_2)
        col_palette <- unlist(strsplit(col_paste, split = " "))
        color = "Type"
    }
    if(distribution){
        plot <- ggplot(data = plot_data, aes(y = as.factor(Distance),
                                         x = as.numeric(abs(FCdiff)),
                                         color = .data[[color]])) + theme_minimal() + ylab("Distance") +
            xlab("Mean Absolute Fold Change difference")
        if(violin){
            plot <- plot + geom_violin()
        } else{
            plot <- plot + geom_boxplot()
        }
        
    } else{
        plot <- ggplot(data = plot_data, aes(x = as.factor(Distance), 
                                             y = as.numeric(MeanAbsFCdifference), 
                                             color = .data[[color]], group = Id)) + theme_minimal() + 
            xlab("Distance") + ylab("Mean Absolute Fold Change difference") + 
            geom_errorbar(aes(ymin = as.numeric(MeanAbsFCdifference) - as.numeric(StandardError), 
                        ymax = as.numeric(MeanAbsFCdifference) + as.numeric(StandardError)), width=.1) + 
            geom_point() + geom_line() 
    }
    if(palette){
        plot <- plot + scale_colour_manual(values = col_palette)
    }
    
    if(random){
        plot <- plot + facet_grid(cols = vars(.data[["Class"]]))
    }
    return(plot)
}

#### Master Function ####

calc_fc_distance_plot <- function(prot_dt, prot_col, prot_graph, max_dist, random = FALSE, 
                                  ntries = 50, distribution = FALSE, violin = FALSE, 
                                  return_dt = FALSE, palette = TRUE){
    is_num <- sapply(prot_dt,function(x){
        is.numeric(x)
    })
    
    if("only" %in% prot_col & length(which(!is_num)) == 1){
        prot_col <- which(!is_num)
    } else if(is.numeric(prot_col) | is.character(prot_col)){
        prot_col <- prot_col
    }
    distMatrix <- distances(prot_graph, v=V(prot_graph), to=V(prot_graph))
    distMatrix[upper.tri(distMatrix)] <- Inf

    mat_dist <- unique(as.vector(distMatrix))
    mat_dist <- mat_dist[!is.infinite(mat_dist)]
    mat_dist <- max(mat_dist)
    if(mat_dist < max_dist){
        max_dist <- mat_dist
    }
    
    prot_dt <- prot_dt[prot_dt[[prot_col]] %in% rownames(distMatrix),]
    
    prot_data_fc <- prot_dt[is_num]
    prot_data_info <- prot_dt[[prot_col]]
    class <- colnames(prot_data_fc)
    rownames(prot_data_fc) <- prot_data_info
    
    mean_fc_dt <- calculate_fc_distance(prot_data_fc = prot_data_fc, prot_data_info = prot_data_info, 
        distMatrix = distMatrix, max_dist = max_dist, ntries = ntries, 
        random = random, full_dt = distribution, class = class)
    
    mean_fc_dist_plot <- fc_distance_plot(mean_fc_dt = mean_fc_dt, max_dist = max_dist, 
                                        random = random, distribution = distribution, 
                                        violin = violin, palette = palette)
    if(return_dt){
        return(list(mean_fc_dt, mean_fc_dist_plot))
    }
    return(mean_fc_dist_plot)
}

#### Module Analysis ####

#### Consensus Cluster ####

calculate_consensus_cluster <- function(graph, ntries, clus_fun = cluster_infomap, 
                                        rand.seed = 12345, edge_thr = 0.2, reunite_vertex = TRUE){
    
    consensus_weight_last <- 0
    repeat {
        set.seed(rand.seed)
        consensus_links <- lapply(1:ntries, function(ntry){
            message(ntry)
            infomap_clus <- do.call(clus_fun, list(graph = graph))
            infomap_res <- communities(infomap_clus)
            clus_res <- lapply(infomap_res, function(clus){
                if(length(clus) == 1){return(NA)}
                combn(sort(clus), 2, function(x){paste(x, collapse = "_")})
            })
            unlist(clus_res)
        })
        consensus_links <- unlist(consensus_links[!is.na(consensus_links)])
        consensus_links <- table(consensus_links)
        consensus_adj_list <- as.data.frame(do.call(rbind, strsplit(names(consensus_links), split = "_")))
        consensus_adj_list$weight <- as.numeric(consensus_links)
        
        consensus_graph <- graph_from_data_frame(consensus_adj_list, directed = FALSE)
        
        edge_list <- E(consensus_graph)
        consensus_graph_filtered <- delete.edges(consensus_graph, edge_list[edge_list$weight <= (ntries*edge_thr)])
        
        broken_nodes <- degree(consensus_graph_filtered) == 0
        
        if(any(broken_nodes)){
            edges_to_connect <- lapply(names(which(broken_nodes)), function(node){
                connected_edges <- edge_list[from(node)]
                connected_edges_max <- connected_edges[connected_edges$weight == max(connected_edges$weight)]
            })
            edges_to_connect <- do.call(c, edges_to_connect)
            consensus_subgraph <- subgraph.edges(consensus_graph, eids = edges_to_connect, delete.vertices = TRUE)
            consensus_graph_filtered <- add.edges(consensus_graph_filtered, apply(as_edgelist(consensus_subgraph), 1, c), 
                                                attr = list(weight = E(consensus_subgraph)$weight))
        }
        
        consensus_weight <- mean(get.edge.attribute(consensus_graph_filtered, name = "weight")/ntries)
        message(consensus_weight)
        
        if(consensus_weight == 1 | abs(consensus_weight - consensus_weight_last) < 1e-6){
            break
        } else{
            consensus_weight_last <- consensus_weight
            graph <- consensus_graph_filtered
        }
    
    }
    consensus_graph_filtered
}

#### Significance testing ####
#### Fold-change distribution in modules ####

significance_statistic <- function(values){
    mean(values)/sd(values)
}

significance_test_z <- function(fc_cluster, ctrs_filt, module_length, 
                                min_cluster_num, nrep, rand.seed){
    fc_cluster <- fc_cluster[!is.na(fc_cluster)]
    ctrs_filt <- ctrs_filt[!is.na(ctrs_filt)]
    
    module_length <- length(fc_cluster)
    
    if(length(fc_cluster) < min_cluster_num | length(unique(fc_cluster)) < min_cluster_num){
        return(list(statistic = NA, p.value = NA, regulated = NA))
    }
    observed_statistic <- significance_statistic(values = fc_cluster)
    
    set.seed(rand.seed)
    # random_statistics <- sapply(seq_len(nrep), function(rand_rep){
    #     random_fc <- sample(ctrs_filt, size = module_length, replace = FALSE)
    #     significance_statistic(values = random_fc)
    # })
    random_data <- matrix(sample(ctrs_filt, size = module_length*nrep, replace = TRUE), 
                          nrow = module_length, ncol = nrep)
    
    random_statistics <- colMeans(random_data)/colSds(random_data)
    
    positive_stat <- observed_statistic > random_statistics
    module_perc <- (sum(positive_stat) + 1)/(nrep + 1)
    module_perc2 <- (sum(!positive_stat) + 1)/(nrep + 1)
    #module_pvalue <- min(p_vals <- c(module_perc, 1 - module_perc)) * 2
    module_pvalue <- min(p_vals <- c(module_perc, module_perc2)) * 2
    
    list(statistic = observed_statistic, p.value = module_pvalue, 
         regulated = ifelse(which.min(p_vals) == 1, "Down", "Up"))
}

significance_test_binomial <- function(fc_cluster = fc_cluster, 
                            ctrs_filt = ctrs_filt, module_length = module_length, 
                            min_cluster_num = min_cluster_num, nrep = nrep, 
                            rand.seed = rand.seed){
    if(length(fc_cluster) < min_cluster_num){
        return(list(statistic = NA, p.value = NA, regulated = NA))
    }
    pos_fc <- sum(ifelse(fc_cluster >= 0, TRUE, FALSE))
    binom_results <- binom.test(x = pos_fc, alternative = "two.sided", n = module_length, p = 0.5)
    return(list(statistic = binom_results$statistic, p.value = binom_results$p.value, regulated = NA))
}


#### GO Significance Tests ####

extract_data <- function(cluster_annotation, keep_cluster, annotation_class = "clusterProfiler"){
    switch (annotation_class,
        "clusterProfiler" = {
            cluster_communities <- cluster_annotation$cluster_communities[keep_cluster]
            
            enrich_results <- cluster_annotation$clusterAnnotations@compareClusterResult
            enrich_results <- enrich_results[enrich_results$Cluster %in% names(cluster_communities),]
            geneSets <- cluster_annotation$geneSets
            geneSets <- geneSets[names(geneSets) %in% enrich_results$ID]
            
            return(list(enrich_results = enrich_results, 
                        cluster_communities = cluster_communities, 
                        geneSets = geneSets, 
                        universe = cluster_annotation$universe))
        },
        "gProfiler" = {
            cluster_communities <- cluster_annotation$cluster_communities[keep_cluster]
            
            enrich_results <- cluster_annotation$gProfiler_res$result
            enrich_results["geneID"] <- cluster_annotation$uni_go_module
            
            names(enrich_results)[c(1,9, 11)] <- c("Cluster", "ID", "Description")
            
            enrich_results <- enrich_results[enrich_results$Cluster %in% names(cluster_communities),]
            geneSets <- cluster_annotation$geneSets
            geneSets <- geneSets[names(geneSets) %in% enrich_results$ID]
            
            return(list(enrich_results = enrich_results, 
                        cluster_communities = cluster_communities, 
                        geneSets = geneSets, 
                        universe = cluster_annotation$universe))
        }
    )
    
}

calculate_significant_modules <- function(cluster_membership, data_fc, 
                                          data_names, min_cluster_num = 2, test = "z.resampling", 
                                          nrep = 10000, conf.level = 0.95, 
                                          rand.seed = 193923, p.adjust.method = "fdr"){
    ctrs_name <- names(data_fc)
    ctrs <- data_fc[[1]]
        
    ctrs_filt <- ctrs[!is.na(ctrs)]
    
    data_names_filt <- data_names[!is.na(ctrs)]
    
    significance_test_results <- lapply(seq_along(cluster_membership), function(cluster_id){
        if(!all(is.null(names(cluster_membership)))){
            module_num <- names(cluster_membership)[cluster_id]
        } else{
            module_num <- cluster_id
        }
        
        data_names_cluster <- cluster_membership[[cluster_id]]    
        
        if(length(data_names_cluster) < min_cluster_num){
            return(
                data.frame(
                    contrast = ctrs_name,
                    module = module_num, 
                    data_fc = "Not enough values", 
                    mean_fc = "Not enough values",
                    statistic = "Not enough values", 
                    p.value = "Not enough values", 
                    regulated = "Not enough values",
                    data_names = paste(data_names_cluster, collapse = ";")
                )
            )
        }
        module_length <- length(data_names_cluster)
        found_names <- data_names_filt %in% data_names_cluster
        
        fc_cluster <- ctrs_filt[found_names]
        names_cluster <- data_names_filt[found_names]
    
        message(cluster_id)
        
        switch (test,
                "z.resampling" = {
                    test_results <- significance_test_z(fc_cluster = fc_cluster,
                                                        ctrs_filt = ctrs_filt, module_length = module_length, 
                                                        min_cluster_num = min_cluster_num, nrep = nrep, rand.seed = rand.seed)
                },
                "binomial" = {
                    test_results <- significance_test_binomial(fc_cluster = fc_cluster,
                                                               ctrs_filt = ctrs_filt, module_length = module_length, 
                                                               min_cluster_num = min_cluster_num, nrep = nrep, rand.seed = rand.seed)
                }
        )
        
        return(data.frame(
            contrast = ctrs_name,
            module = module_num, 
            data_fc = paste(fc_cluster, collapse = ";"), 
            mean_fc = mean(as.numeric(fc_cluster)),
            statistic = test_results[["statistic"]], 
            p.value = test_results[["p.value"]], 
            regulated = test_results[["regulated"]],
            data_names = paste(names_cluster, collapse = ";")))
    })
    significance_test_results <- do.call(rbind, significance_test_results)
    significance_test_results$contrast <- ctrs_name
    significance_test_results$adj.p.value <- p.adjust(significance_test_results$p.value, 
                                                      method = p.adjust.method)
    return(significance_test_results)
}

enrichGO_module_tests <- function(data_fc, data_names, annotation_results, 
                                  compare_mode, p.adjust.method, min_length = 2, 
                                  nrep = 9999, rand.seed = 1234, percentage_overlap = 0.5){
    contrast_id <- names(data_fc)
    contrast <- data_fc[[contrast_id]]
    
    clus_enrich_df <- annotation_results$enrich_results
    
    cluster_results <- apply(clus_enrich_df, 1, function(enriched_term){
        #message(enriched_term[["ID"]])
        
        unis_p <- unlist(strsplit(enriched_term[["geneID"]], split = "/"))
        
        switch(compare_mode,
               "allSameGOnet" = {
                   unis_go <- annotation_results$geneSets[[enriched_term[["ID"]]]]
               },
               "allModule" = {
                   # unis_go <- names(clus_enrich@gene2Symbol)
                   unis_go <- annotation_results$cluster_communities[[enriched_term[["Cluster"]]]]
               },
               "allDetected" = {
                   unis_go <- annotation_results$universe
               }
        )
        found_data <- data_names %in% unis_p
        fc_cluster <- contrast[found_data]
        
        test_results <- significance_test_z(fc_cluster = fc_cluster, 
                                            ctrs_filt = contrast[data_names %in% unis_go], 
                                            module_length = length(unis_p), 
                                            nrep = nrep, rand.seed = rand.seed, 
                                            min_cluster_num = min_length)
        data.frame(
            contrast = contrast_id,
            module = enriched_term[["Cluster"]],
            test = compare_mode,
            term_id = enriched_term[["ID"]], 
            term_description = enriched_term[["Description"]],
            data_fc = paste(fc_cluster, collapse = ";"),
            mean_fc = mean(as.numeric(fc_cluster), na.rm = TRUE), 
            statistic = test_results[["statistic"]], 
            p.value = test_results[["p.value"]],
            regulated = test_results[["regulated"]],
            data_names = paste(data_names[found_data], collapse = ";"))
    })
    cluster_results <- do.call(rbind, cluster_results)
    cluster_results <- cluster_results[!is.na(cluster_results$p.value),]
    if(p.adjust.method == "independent_tests"){
        adj_pvals <- cluster_results$p.value * independent_test_p_val_adjust(module_results = cluster_results, 
                                                                             percentage_overlap = percentage_overlap)
        cluster_results$adj.p.value <- ifelse(adj_pvals > 1,  1, adj_pvals)
    } else{
        cluster_results$adj.p.value <- p.adjust(cluster_results$p.value, method = p.adjust.method)    
    }
    
    cluster_results
}

enrichGO_tests <- function(data_fc, data_names, annotation_results, 
                           p.adjust.method, min_length = 2, nrep = 9999, 
                           rand.seed = 1234, percentage_overlap = 0.5){
    enrich_results <- annotation_results$enrich_results
    enrich_results <- unique(enrich_results[c("ID", "Description")])
    
    go_network_list <- annotation_results$geneSets[enrich_results[["ID"]]]
    
    unis_go <- annotation_results$universe
    
    contrast_id <- names(data_fc)
    contrast <- data_fc[[contrast_id]]
    
    cluster_results <- lapply(enrich_results$ID, function(go_id){
        #message(go_id)
        unis_p <- go_network_list[[go_id]]
        
        found_dt <- data_names %in% unis_p
        fc_cluster <- contrast[found_dt]
        
        test_results <- significance_test_z(fc_cluster = fc_cluster, 
                                            ctrs_filt = contrast[data_names %in% unis_go], 
                                            module_length = length(unis_p), 
                                            nrep = nrep, rand.seed = rand.seed, 
                                            min_cluster_num = min_length)
        data.frame(
            contrast = contrast_id,
            module = NA,
            test = "allGOnetwork",
            term_id = go_id, 
            term_description = enrich_results$Description[enrich_results$ID == go_id],
            data_fc = paste(fc_cluster, collapse = ";"),
            mean_fc = mean(as.numeric(fc_cluster), na.rm = TRUE), 
            statistic = test_results[["statistic"]], 
            p.value = test_results[["p.value"]],
            regulated = test_results[["regulated"]],
            data_names = paste(data_names[found_dt], collapse = ";"))
    })
    cluster_results <- do.call(rbind, cluster_results)
    
    if(p.adjust.method == "independent_tests"){
        adj_pvals <- cluster_results$p.value * independent_test_p_val_adjust(module_results = cluster_results, 
                                                                             percentage_overlap = percentage_overlap)
        cluster_results$adj.p.value <- ifelse(adj_pvals > 1,  1, adj_pvals)
    } else{
        cluster_results$adj.p.value <- p.adjust(cluster_results$p.value, method = p.adjust.method)
    }
    cluster_results
}

module_full_tests <- function(data_fc, data_names, annotation_results, 
                            module_test = "z.resampling", 
                            module_p.adjust.method = "fdr", 
                            enrich_method = "clusterProfiler",
                            p.adjust.method = "fdr", min_length = 2, 
                            nrep = 9999, rand.seed = 1234){
    
    cluster_membership <- annotation_results$cluster_communities
    clus_keep <- sapply(cluster_membership, function(x){length(x) >= min_length})
    cluster_membership <- cluster_membership[clus_keep]
    
    annotation_results <- extract_data(annotation_results, clus_keep, annotation_class = enrich_method)
    
    full_data <- lapply(seq_along(data_fc), function(contrast){
        
        module_results <- calculate_significant_modules(
            cluster_membership = cluster_membership, data_fc = data_fc[contrast], 
            data_names = data_names, min_cluster_num = min_length, test = module_test, 
            nrep = nrep, conf.level = 0.95, rand.seed = rand.seed, 
            p.adjust.method = module_p.adjust.method)
            
        compare_mode <- c("allSameGOnet", "allModule", "allDetected")
        GO_module_results <- lapply(compare_mode, function(comp){
            message(comp)
            enrichGO_module_tests(data_fc = data_fc[contrast], data_names = data_names, 
                                  annotation_results = annotation_results, compare_mode = comp,
                                  p.adjust.method = p.adjust.method, min_length = min_length, 
                                  nrep = nrep, rand.seed = rand.seed)
        })
        
        names(GO_module_results) <- compare_mode
        
        GO_network_results <- enrichGO_tests(data_fc = data_fc[contrast], 
                                data_names = data_names, 
                                annotation_results = annotation_results,
                                p.adjust.method = p.adjust.method, 
                                min_length = min_length, nrep = nrep, rand.seed = rand.seed)
        list(module_results = module_results, 
             GO_module_results = GO_module_results, 
             GO_network_results = GO_network_results, 
             seed = rand.seed, nrep = nrep)
    })
    names(full_data) <- names(data_fc)
    full_data
    # mean_data_results <- GO_network_results$
}


#### Final Plots/Results ####

simplify_module_tests <- function(GO_analysis_data, ontology = "bp", go_type = "specific"){
    switch(go_type, 
           "specific" = {go_type <- "out"},
           "general" = {go_type <- "in"})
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

significant_GO_module_table <- function(GO_analysis_data, GO_net_threshold = 2/3, 
                                        sig_test_threshold = 2/3, adj.pvalue = 0.05, remove_go = TRUE){
    go_module_summary <- summarize_go_module_analysis(GO_analysis_data = GO_analysis_data, 
                                                      GO_net_threshold = GO_net_threshold, 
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

significant_violin_plot <- function(GO_analysis_data, GO_net_threshold = 2/3, 
                                    GO_net_test = c("allSameGOnet", "allModule", "allDetected"),
                                    sig_test_threshold = 2/3, 
                                    sig_test = c("GO_module", "module", "GO_network"), adj.pvalue = 0.05, 
                                    remove_go = TRUE, univariate_sig){
    go_module_summary <- summarize_go_module_analysis(GO_analysis_data = GO_analysis_data, 
                                                      GO_net_threshold = GO_net_threshold, GO_net_test = GO_net_test,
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

fc_histogram <- function(module_analysis_results, univariate_results, 
                         GO_net_threshold = 2/3, GO_net_test = c("allSameGOnet", "allModule", "allDetected"), 
                         sig_test_threshold = 2/3, sig_test = c("GO_module", "module", "GO_network"),
                         test_plot = c("GO_Module_data", "Module_data", "GO_data", "Univariate")){
    summarized_res <- lapply(module_analysis_results, function(ctrs_res){
        summarize_go_module_analysis(ctrs_res,
                                     GO_net_threshold = GO_net_threshold, GO_net_test = GO_net_test,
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

significant_module_violin_plot <- function(GO_analysis_data, GO_net_threshold = 2/3, GO_net_test = c("allDetected"), 
                                    adj.pvalue = 0.05, remove_go = TRUE){
    go_module_summary <- summarize_go_module_analysis(GO_analysis_data = GO_analysis_data, 
                                                      GO_net_threshold = GO_net_threshold, 
                                                      GO_net_test = GO_net_test,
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
    
    # if(!missing(univariate_sig)){
    #     univariate_sig_list <- univariate_sig$adj.P.Val <= 0.05
    #     names(univariate_sig_list) <- rownames(univariate_sig)
    #     
    #     plot_data$univariate_significant <- univariate_sig_list[plot_data$data_names]
    #     plot_data$color_type <- sapply(seq_len(nrow(plot_data)), function(x){
    #         if(is.na(plot_data$univariate_significant[x])){
    #             return(plot_data$type[x])
    #         } else if(plot_data$univariate_significant[x]){
    #             return("Significant Protein")
    #         } else{
    #             return(plot_data$type[x])
    #         }
    #     })
    #     color <- "color_type"
    # } else {
    #     color <- "type"
    # }
    plot_data$significant <- factor(plot_data$significant, levels = c("0", "1", "2", "3"), 
                                    labels = c("No Sig.", "Sig.","2 Sig.","3 Sig."))
    
    
    
    plots_violin <- lapply(unique(plot_data$module), function(module){
        dt_term <- plot_data[plot_data$module == module,]
        dt_term$data_fc <- as.numeric(dt_term$data_fc)
        
        # cols <- c(
        #       "GO Term"   = "#00798c",
        #       "GO Term Module"    = "#d1495b",
        #       "Module" = "#edae49",
        #       "Significant Protein"   = "black"
        #     )
        # shapes <- c(
        #       "GO Term"   = 19,
        #       "GO Term Module"    = 19,
        #       "Module" = 19,
        #       "Significant Protein"  = 17
        #     )
        # sizes <- c(
        #       "GO Term"   = 1,
        #       "GO Term Module"    = 1,
        #       "Module" = 1,
        #       "Significant Protein"  = 3
        #     )
        
        #ggplot(dt_term) + geom_violin(aes(x = type, y = as.numeric(data_fc), fill = type), alpha = 0.5) +
        # browser()
        # ggpubr::ggviolin(dt_term, x = "term_description", y = "data_fc", alpha = 1) + 
        #     geom_point(aes(x= term_description, y = as.numeric(data_fc)),
        #                position = position_jitter(height = 0, seed = 123))+
        #     geom_hline(yintercept = 0) +
        #     ylab("Fold Change distribution (log2)") + xlab(NULL) + theme(legend.title = element_blank()) + 
        #     guides(shape="none", size="none")
        # 
        # ggpubr::ggviolin(dt_term, x = "term_id", y = "data_fc", alpha = 1) + 
        #     geom_hline(yintercept = 0) +
        #     ylab("Fold Change distribution (log2)") + xlab(NULL) + theme(legend.title = element_blank()) + 
        #     guides(shape="none", size="none")
        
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

#### GO independence p-value adjustment ####

independent_test_p_val_adjust <- function(module_results, percentage_overlap = 0.5){
    go_ids <- module_results$term_id
    data_names <- module_results$data_names
    overlap_matrix <- matrix(nrow = length(go_ids), ncol = length(go_ids), dimnames = list(go_ids, go_ids))
    overlap_matrix <- go_overlap(overlap_matrix, data_names)
    go_independent(overlap_matrix)
    
}

go_overlap <- function(go_matrix, go_intersections){
    go_intersections <- lapply(go_intersections, function(x){strsplit(x, split = ";")[[1]]})
    for (go_id in seq_len(nrow(go_matrix))){
        for (go_id_2 in seq_len(ncol(go_matrix))){
            if(go_id == go_id_2){
                go_matrix[go_id, go_id_2] <- 1
                next
            }
            if(go_id < go_id_2){next}
            
            go_data_1 <- go_intersections[[go_id]]
            go_data_2 <- go_intersections[[go_id_2]]
            
            go_matrix[go_id, go_id_2] <- length(intersect(go_data_1, go_data_2))/length(union(go_data_1, go_data_2))
            
        }
    }
    go_matrix
}

go_independent <- function(overlap_matrix, percentage_overlap = 0.5){
    overlap.groups <- NULL
    exclusion.go <- NULL
    ind.independent <- NULL
    
    for (j in seq_len(ncol(overlap_matrix))){
      ind <- which(as.numeric(overlap_matrix[,j]) >= percentage_overlap)
      diff.vect <- intersect(j, exclusion.go)
      if (length(diff.vect)==0){
        if (length(ind)>1){
          exclusion.go <- c(exclusion.go,ind)
          overlap.groups <- c(overlap.groups,j)
        }else{
          ind.independent<-c(ind.independent,j)
        }
      }
    }
    length(overlap.groups) + length(ind.independent)  
}


#### Module Annotation Enrichment Analysis ####

annotate_clusterProfiler <- function(cluster_communities, organism_db = org.Hs.eg.db, universe, qvalueCutoff = 0.05,
                                    pvalueCutoff = 0.05, ont = "BP", pAdjustMethod = "fdr", 
                                    readable = TRUE, keyType = "UNIPROT"){
    if(missing(universe)){
        universe <- unlist(cluster_communities)    
    }
    
    enriched_terms <- lapply(seq_along(cluster_communities), function(cluster_unis_id){
        message(cluster_unis_id)
        cluster_unis <- cluster_communities[[cluster_unis_id]]
        enrichGO(gene = cluster_unis, universe = universe, 
                    OrgDb = organism_db, ont = ont, 
                    pAdjustMethod = pAdjustMethod, readable = readable, 
                    qvalueCutoff = qvalueCutoff, pvalueCutoff = pvalueCutoff, keyType = keyType)
    })
    
    names(enriched_terms) <- names(cluster_communities)
    
    no_found <- sapply(enriched_terms, function(ann){
        dim(ann)[1] == 0
    })
    message(paste0("No enriched terms found for clusters:", names(enriched_terms)[no_found]))
    
    enriched_terms <- enriched_terms[!no_found]
    
    merged_results <- merged_annotations_full(enriched_terms)
    merged_results$cluster_communities <- cluster_communities
    merged_results$universe <- universe
    merged_results
}

annotate_gProfiler <- function(cluster_communities, organism = "hsapiens", universe,
                                    pvalueCutoff = 0.05, ont = "GO:BP", pAdjustMethod = "g_SCS", 
                                    readable = TRUE, keyType = "UNIPROT"){
    if(missing(universe)){
        universe <- unlist(cluster_communities)    
    }
    
    gprofiler_results <- gost(cluster_communities_infomap_website, 
                            user_threshold = pvalueCutoff,
                            organism = organism, 
                            correction_method = pAdjustMethod, 
                            custom_bg = universe, sources = ont)

    unique_go <- unique(gprofiler_results$result$term_id)
    
    go_2_ensg <- gconvert(unique_go, organism = "hsapiens", target = "ENSG")
    go_2_ensg <- go_2_ensg[,c("input", "target")]
    
    ambig_ensg <- lapply(gprofiler_results$meta$genes_metadata$ambiguous, function(q){
        q$gene_id
    })

    ensg_list <- lapply(gprofiler_results$meta$genes_metadata$query, function(q){
        q$mapping
    })
    ensg_list <- unlist(ensg_list)
    names(ensg_list) <- sapply(strsplit(names(ensg_list), split = "\\."), function(x){
        x[2:length(x)]
    })
    
    ensg_full_vector <- c(ensg_list, unlist(ambig_ensg))

    go_2_ensg <- go_2_ensg[go_2_ensg$target %in% ensg_full_vector,]

    
    geneSets <- lapply(unique_go, function(go_id){
        ensg_go <- go_2_ensg$target[go_2_ensg$input == go_id]
        names(ensg_full_vector)[ensg_full_vector %in% ensg_go]
    })
    names(geneSets) <- unique_go
    
    gene_ids <- sapply(seq_len(nrow(gprofiler_results$result)), function(go_module_id){
        unis_go <- geneSets[[gprofiler_results$result$term_id[go_module_id]]]
        
        unis_go <- unis_go[unis_go %in% cluster_communities[[gprofiler_results$result$query[go_module_id]]]]
        paste(unis_go, collapse = "/")
    })
    list(cluster_communities = cluster_communities, 
         gProfiler_res = gprofiler_results, uni_go_module = gene_ids, 
         geneSets = geneSets, universe = universe)
}

merge_annotations_full <- function(cluster_annotation){
    
    merged_annotations <- clusterProfiler::merge_result(cluster_annotation)
    gene_ids <- merged_annotations@compareClusterResult$geneID
    
    uniprot_ids <- sapply(cluster_annotation, function(ann){
        gene_IDs <- strsplit(ann$geneID, split = "/")
        uni_IDs <- sapply(gene_IDs, function(ids){
            unis <- names(ann@gene2Symbol)[ann@gene2Symbol %in% ids]    
            paste(unis, collapse = "/")
        })
    })
    uniprot_ids <- unlist(uniprot_ids, recursive = FALSE)
    
    gene_sets_union <- list()
    
    for(i in seq_along(cluster_annotation)){
        ann <- cluster_annotation[[i]]
        
        found <- !(names(ann@geneSets) %in% names(gene_sets_union))
        
        if(any(found)){
            gene_sets_union <- append(gene_sets_union, ann@geneSets[found])    
        }
    }
    
    gene_module_unis <- lapply(cluster_annotation, function(ann){
        ann@gene
    })
    
    merged_annotations@compareClusterResult$geneID <- uniprot_ids
    merged_annotations@geneClusters <- gene_module_unis
    list(cluster_communities = gene_module_unis, clusterAnnotations = merged_annotations, geneSets = gene_sets_union)
}

# For each ontology, get a list of terms at each level from 1:14
# Note: This fails to get terms from level 15 and above for some reason.
# Levels are defined here: https://david.ncifcrf.gov/content.jsp?file=FAQs.html#9
# 
# onts <- c("BP", "CC", "MF")[1]

# Create a list of 3 lists


# Recommended to save ont_list

# x is an object of class gseaResult, in this case
# ont <- x@setType # Use x@setType for GSEA results and x@ontology for SEA results
# 
# # For each ID, get the levels where it appears.
# # Also get the first (most general) level where it appears.
# ont_list <- lapply(onts, function(ont){
#     # For levels 1-14, get the GO terms
#     lapply(1:14, function(level) {
#         clusterProfiler:::getGOLevel(ont, level)
#     })
# })
# # Set the names to easily access elements later
# names(ont_list) <- onts

simplify_by_go_level <- function(table, ont = "BP", ontology_list){
    table %<>% 
        mutate(
            # All levels
            GO_levels = sapply(ID, function(ID) {
            # Alternatively, use min(which(...)) to just get the most general level
            which(
                unlist(lapply(ontology_list[[ont]], function(s) ID %in% s))
                )
            }),
            # Most general level (lowest value)
            first_GO_level = unlist(lapply(GO_levels, min))
        )
    # If GO terms have a high similarity, select the more general one
    simplify(table, cutoff = 0.7, by = "first_GO_level", select_fun = min)
}


