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
    
    if(prot_col == "only" & length(which(!is_num)) == 1){
        prot_col <- which(!is_num)
    } else if(is.numeric(prot_col) | is.character(prot_col)){
        prot_col <- prot_col
    }
    distMatrix <- distances(int_nw, v=V(prot_graph), to=V(prot_graph))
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

calculate_consensus_cluster <- function(graph, ntries, clus_fun, rand.seed = 12345, edge_thr = 0.2, reunite_vertex = TRUE){
    
    consensus_weight_last <- 0
    repeat {
        consensus_links <- lapply(1:ntries, function(ntry){
            message(ntry)
            set.seed(as.numeric(ntry) * rand.seed)
            infomap_clus <- infomap.community(graph = graph)
            infomap_res <- communities(infomap_clus)
            clus_res <- lapply(infomap_res, function(clus){
                combn(sort(clus), 2, function(x){paste(x, collapse = "_")})
            })
            unlist(clus_res)
        })
        consensus_links <- unlist(consensus_links)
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
    mean(values, na.rm = TRUE)/sd(values, na.rm = TRUE)
}

significance_test_z <- function(fc_cluster, ctrs_filt, module_length, 
                                min_cluster_num, nrep, rand.seed){
    if(length(fc_cluster) <= min_cluster_num){
        return(list(statistic = NA, p.value = NA))
    }
    observed_statistic <- significance_statistic(values = fc_cluster)
    
    set.seed(rand.seed)
    random_statistics <- sapply(1:nrep, function(rand_rep){
        random_fc <- sample(ctrs_filt, size = module_length, replace = FALSE)
        significance_statistic(values = random_fc)
    })
    module_perc <- (sum(observed_statistic > random_statistics) + 1)/(nrep + 1)
    browser()
    module_pvalue <- min(p_vals <- c(module_perc, 1 - module_perc)) * 2
    list(statistic = observed_statistic, p.value = module_pvalue, 
         regulated = ifelse(which.min(p_vals) == 1, "Down", "Up"))
}

significance_test_binomial <- function(fc_cluster = fc_cluster, 
                            ctrs_filt = ctrs_filt, module_length = module_length, 
                            min_cluster_num = min_cluster_num, nrep = nrep, 
                            rand.seed = rand.seed){
    if(length(fc_cluster) <= min_cluster_num){
        return(list(statistic = NA, p.value = NA))
    }
    pos_fc <- sum(ifelse(fc_cluster >= 0, TRUE, FALSE))
    binom_results <- binom.test(x = pos_fc, alternative = "two.sided", n = module_length, p = 0.5)
    return(list(statistic = binom_results$statistic, p.value = binom_results$p.value))
}

calculate_significant_modules <- function(cluster_membership, data_fc, 
                                          data_names, min_cluster_num = 2, test = "z.resampling", 
                                          nrep = 10000, conf.level = 0.95, 
                                          rand.seed = 193923, p.adjust.method = "fdr"){
    lapply(names(data_fc), function(ctrs_name){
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
            
            if(length(data_names_cluster) < min_cluster_num){return(NA)}
            
            module_length <- length(data_names_cluster)
            fc_cluster <- ctrs_filt[data_names_filt %in% data_names_cluster]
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
                data_names = paste(data_names_cluster, collapse = ";")))
        })
        significance_test_results <- do.call(rbind, significance_test_results)
        significance_test_results$contrast <- ctrs_name
        significance_test_results$adj.p.value <- p.adjust(significance_test_results$p.value, 
                                                          method = p.adjust.method)
        return(significance_test_results)
    })[[1]]
}

#### GO Significance Tests ####

enrichGO_module_tests <- function(data_fc, data_names, annotation_results, 
                                  compare_mode, p.adjust.method, min_length = 2, 
                                  nrep = 9999, rand.seed = 1234, percentage_overlap = 0.5){
    lapply(names(data_fc), function(contrast_id){
        contrast <- data_fc[[contrast_id]]
        cluster_results <- lapply(seq_along(annotation_results), function(clus_enrich_num){
            clus_enrich <- annotation_results[[clus_enrich_num]]
            clus_enrich_df <- as.data.frame(clus_enrich)
            message(clus_enrich_num)
            term_results <- apply(clus_enrich_df, 1, function(enriched_term){
                message(enriched_term[["ID"]])
                genes_clus <- unlist(strsplit(enriched_term[["geneID"]], split = "/"))
                
                if(is.null(clus_enrich@gene2Symbol)){
                    unis_p <- genes_clus    
                } else{
                    unis_p <- names(clus_enrich@gene2Symbol)[clus_enrich@gene2Symbol %in% genes_clus]    
                }
                
                switch(compare_mode,
                    "allSameGOnet" = {
                        unis_go <- clus_enrich@geneSets[[enriched_term[["ID"]]]]
                    },
                    "allModule" = {
                        # unis_go <- names(clus_enrich@gene2Symbol)
                        unis_go <- clus_enrich@universe
                    },
                    "allDetected" = {
                        unis_go <- data_names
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
                    module = names(annotation_results)[[clus_enrich_num]],
                    test = compare_mode,
                    term_id = enriched_term[["ID"]], 
                    term_description = enriched_term[["Description"]],
                    data_fc = paste(fc_cluster, collapse = ";"),
                    mean_fc = mean(as.numeric(fc_cluster)), 
                    statistic = test_results[["statistic"]], 
                    p.value = test_results[["p.value"]],
                    regulated = test_results[["regulated"]],
                    data_names = paste(data_names[found_data], collapse = ";"))
            })
            do.call(rbind, term_results)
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
    })[[1]]
}

enrichGO_tests <- function(data_fc, data_names, annotation_results, 
                           compare_mode, p.adjust.method, min_length = 2, 
                           nrep = 9999, rand.seed = 1234, percentage_overlap = 0.5){
    go_network_list <- list()
    go_network_ids <- vector()
    for(cluster_dt in seq_along(annotation_results)){
        cluster_dt <- annotation_results[[cluster_dt]]
        sig_dt <- as.data.frame(cluster_dt)
        if(dim(sig_dt)[1] == 0){next}
        sig_dt_ids <- setdiff(sig_dt$ID, names(go_network_list))
        go_network_list <- append(go_network_list, cluster_dt@geneSets[sig_dt_ids])
        
        sig_dt_desc <- sig_dt$Description
        names(sig_dt_desc) <- sig_dt$ID
        
        sig_dt_desc <- sig_dt_desc[setdiff(names(sig_dt_desc), names(go_network_ids))]
        go_network_ids <- append(go_network_ids, sig_dt_desc)
    }
    unis_go <- annotation_results[[1]]@universe
    
    lapply(names(data_fc), function(contrast_id){
        contrast <- data_fc[[contrast_id]]
        cluster_results <- lapply(names(go_network_ids), function(go_id){
            message(go_id)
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
                term_description = go_network_ids[go_id],
                data_fc = paste(fc_cluster, collapse = ";"),
                mean_fc = mean(as.numeric(fc_cluster)), 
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
    })[[1]]
}

clusterProfiler_module_tests <- function(data_fc, data_names, 
                                         annotation_results, compare_mode, 
                                         p.adjust.method, min_length = 2, 
                                         nrep = 9999){
    go_prots <- AnnotationDbi::select(x = org.Hs.eg.db, keys = annotation_results$result$term_id, 
                                      columns = "UNIPROT", keytype = "GO")
    go_prots <- go_prots[go_prots$UNIPROT %in% data_names,]
    
    lapply(names(data_fc), function(contrast_id){
        contrast <- data_fc[[contrast_id]]
        term_results <- apply(annotation_results$result, 1, function(enriched_term){
            browser()
            message(enriched_term[["term_id"]])
            
            if(compare_mode == "allGOnet"){
                unis_p <- unique(go_prots$UNIPROT[go_prots$GO == enriched_term[["term_id"]]])
            } else if(compare_mode == "allGOnet"){
                
            }else{
                unis_p <-  unique(annotation_results$meta$query_metadata$queries[[enriched_term[["query"]]]][annotation_results$meta$query_metadata$queries[[enriched_term[["query"]]]] %in% 
                                      go_prots$UNIPROT[go_prots$GO == enriched_term[["term_id"]]]])    
            }
            switch(compare_mode,
                "allSameGOnet" = {
                    unis_go <- unique(go_prots$UNIPROT[go_prots$GO == enriched_term[["term_id"]]])
                },
                "allModule" = {
                    unis_go <- annotation_results$meta$query_metadata$queries[[enriched_term[["query"]]]]
                },
                "allDetected" = {
                    unis_go <- data_names
                },
                "allGOnet" = {
                    unis_go <- data_names
                }
            )
            
            fc_cluster <- contrast[data_names %in% unis_p]
            
            test_results <- significance_test_z(fc_cluster = fc_cluster, 
                                                ctrs_filt = contrast[data_names %in% unis_go], 
                                                module_length = length(unis_p), 
                                                nrep = nrep, rand.seed = rand.seed, 
                                                min_cluster_num = min_length)
            data.frame(
                contrast = contrast_id,
                module = names(annotation_results)[[clus_enrich_num]],
                test = compare_mode,
                term_id = enriched_term[["ID"]], 
                term_description = enriched_term[["Description"]],
                term_fc = paste(fc_cluster, collapse = ";"),
                mean_fc = mean(as.numeric(fc_cluster)), 
                statistic = test_results[["statistic"]], 
                p.value = test_results[["p.value"]], 
                data_names = paste(unis_p, collapse = ";"))
        })
        do.call(rbind, term_results)
        cluster_results <- do.call(rbind, cluster_results)
        cluster_results$adj.p.value <- p.adjust(cluster_results$p.value, method = p.adjust.method)
        cluster_results
    })
}

module_full_tests <- function(data_fc, data_names, cluster_membership, 
                            annotation_results, module_test = "z.resampling", 
                            module_p.adjust.method = "fdr",
                            p.adjust.method = "fdr", min_length = 2, 
                            nrep = 9999, rand.seed = 1234){
    full_data <- lapply(seq_along(data_fc), function(contrast){
        
        module_results <- calculate_significant_modules(
            cluster_membership = cluster_membership, data_fc = data_fc[contrast], 
            data_names = data_names, min_cluster_num = min_length, test = module_test, 
            nrep = nrep, conf.level = 0.95, rand.seed = rand.seed, 
            p.adjust.method = module_p.adjust.method)
            
        compare_mode <- c("allSameGOnet", "allModule", "allDetected")
        GO_module_results <- lapply(compare_mode, function(comp){
            enrichGO_module_tests(data_fc = data_fc[contrast], data_names = data_names, 
                                  annotation_results = annotation_results, compare_mode = comp,
                                  p.adjust.method = p.adjust.method, min_length = min_length, 
                                  nrep = nrep, rand.seed = rand.seed)
        })
        # GO_module_results_summary <- GO_module_results[[1]] 
        # GO_module_results_summary$
        names(GO_module_results) <- compare_mode
        
        GO_network_results <- enrichGO_tests(data_fc = data_fc[contrast], data_names = data_names, 
                                  annotation_results = annotation_results, compare_mode = com,
                                  p.adjust.method = p.adjust.method, min_length = min_length, 
                                  nrep = nrep, rand.seed = rand.seed)
        list(module_results = module_results, GO_module_results = GO_module_results, GO_network_results = GO_network_results)
    })
    names(full_data) <- names(data_fc)
    full_data
    # mean_data_results <- GO_network_results$
    
}

summarize_go_module_analysis <- function(GO_analysis_data, GO_net_threshold = 2/3, 
                                         sig_test_threshold = 2/3, adj.pvalue = 0.05, 
                                         remove_go = TRUE){
    
    go_module_data <- GO_analysis_data[[2]][[1]]
    go_module_data$type <- "GO Term Module"
    
    go_res <- go_module_data[,c("contrast", "module", 
                                "term_id","term_description")]
    
    go_res$GO_Module_mean_FC <- go_module_data[,c("mean_fc")]
    go_res$allSameGOnet_adj_pvalue <- go_module_data[,c("adj.p.value")]
    
    go_all_module <- GO_analysis_data[[2]][[2]]
    #go_res$allModule_mean_FC <- go_all_module[,c("mean_fc")]
    go_res$allModule_adj_pvalue <- go_all_module[,c("adj.p.value")]
    
    go_all_detected <- GO_analysis_data[[2]][[3]]
    #go_res$allDetected_mean_FC <- go_all_detected[,c("mean_fc")]
    go_res$allDetected_adj_pvalue <- go_all_detected[,c("adj.p.value")]
    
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
    
    
    go_module_sig <- apply(go_res[,c("allSameGOnet_adj_pvalue", 
                                       "allModule_adj_pvalue", 
                                       "allDetected_adj_pvalue")], 1, 
                           function(p_vals){
                               sum(p_vals <= adj.pvalue)/length(p_vals) >= GO_net_threshold
                           }
    )
    module_sig <- go_res$Module_adj_pvalue <= adj.pvalue
    go_term_sig <- go_res$GO_Term_adj_pvalue <= adj.pvalue
    
    significant_module_terms <- apply(cbind(go_module_sig, module_sig, go_term_sig), 1, function(p_vals){
        sum(p_vals)/length(p_vals) >= sig_test_threshold
    })
    go_res$module_sig <- module_sig
    go_res$go_term_sig <- go_term_sig
    go_res$significant_module_terms <- significant_module_terms
    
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

#### Final Plots/Results ####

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
                                    sig_test_threshold = 2/3, adj.pvalue = 0.05, 
                                    remove_go = TRUE){
    go_module_summary <- summarize_go_module_analysis(GO_analysis_data = GO_analysis_data, 
                                                      GO_net_threshold = GO_net_threshold, 
                                                      sig_test_threshold = sig_test_threshold, 
                                                      adj.pvalue = adj.pvalue, remove_go = remove_go)
    plot_data <- do.call(rbind, go_module_summary[["data_summary"]])
    plot_data <- apply(plot_data, 1, function(term){
        data.frame(contrast = term["contrast"], module = term["module"], 
                    test = term["test"], term_id = term["term_id"], 
                    term_description = term["term_description"], 
                    mean_fc = term["mean_fc"], statistic = term["statistic"], 
                    p.value = term["p.value"], regulated = term["regulated"], 
                    adj.pvalue = term["adj.p.value"], type = term["type"], 
                    data_fc = strsplit(term["data_fc"], split = ";")[[1]], 
                    data_names = strsplit(term["data_names"], split = ";")[[1]], 
                    row.names = NULL)
    })
    plot_data <- do.call(rbind, plot_data)
    
    plots_violin <- lapply(unique(plot_data$term_id), function(term){
        dt_term <- plot_data[plot_data$term_id == term,]
        dt_term$data_fc <- as.numeric(dt_term$data_fc)
        # ggplot(dt_term) + geom_violin(aes(x = type, y = as.numeric(data_fc), color = type)) 
        ggpubr::ggviolin(dt_term, x = "type", y = "data_fc", color = "type") + 
            geom_point(aes(x= type, y = as.numeric(data_fc), color = type, alpha = 0.5),
                       position = position_jitterdodge(seed = 1, dodge.width = 0.9))+
            facet_grid(cols = vars(module)) + geom_hline(yintercept = 0) +
            ggtitle(label = paste(term, unique(dt_term$term_description))) + guides(alpha = "none") + 
            ylab("Fold Change distribution (log2)") + xlab(NULL) + theme(legend.title = element_blank())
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
    for (go_id in seq_len(nrow(go_matrix))){
        for (go_id_2 in seq_len(ncol(go_matrix))){
            if(go_id == go_id_2){
                go_matrix[go_id, go_id_2] <- 1
                next
            }
            if(go_id < go_id_2){next}
            
            go_data_1 <- strsplit(go_intersections[go_id], ";")[[1]]
            go_data_2 <- strsplit(go_intersections[go_id_2], ";")[[1]]
            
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

annotate_cluster_tables <- function(cluster_communities, organism_db = org.Hs.eg.db, universe, qvalueCutoff = 0.05,
                                    pvalueCutoff = 0.05, ont = "BP", pAdjustMethod = "fdr", 
                                    readable = TRUE, full_enrich = FALSE, keyType = "UNIPROT"){
    if(missing(universe)){
        universe <- unlist(cluster_communities)    
    }
    
    found_entrez <- lapply(cluster_communities, function(cluster_unis){
        enrich_dt <- enrichGO(gene = cluster_unis, universe = universe, 
                              OrgDb = organism_db, ont = ont, 
                              pAdjustMethod = pAdjustMethod, readable = readable, 
                              qvalueCutoff = qvalueCutoff, pvalueCutoff = pvalueCutoff, keyType = keyType)
        return(enrich_dt)
    })
    
    if(full_enrich){
        return(found_entrez)    
    }
    go_terms_cluster <- lapply(found_entrez, function(x){
        if(length(x) > 0){
            sig_go <- as.data.frame(x)
            sig_go <- sig_go[order(sig_go$Count, decreasing = TRUE),]
            return(paste(sig_go$Description[1:5], collapse = ";"))
        } else{
            return(NA)
        }
    })
    return(go_terms_cluster)    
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


