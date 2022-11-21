#### Module Analysis ####

#### Consensus Cluster ####

#'@export
#'@title Calculate consensus clustering
#'@param graph An igraph graph
#'@param ntries Number of clusterings to perform for each iteration
#'@param clus_fun Function to use as clustering, it should accept a graph
#'parameter and return a object with a communities accesor (a list of clusters).
#'@param rand.seed Random seed to ensure reproducibility.
#'@param edge_thr Threshold percentage to remove lowly connected edges.
#'@param reunite_vertex Boolean that indicates to reconnect vertex with all its
#'edges removed, and reconnects them with its most connected vertex.
calculate_consensus_cluster <- function(graph, ntries, clus_fun,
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

#### GO independence p-value adjustment ####

.independent_test_p_val_adjust <- function(module_results, percentage_overlap = 0.5){
    go_ids <- module_results$term_id
    data_names <- module_results$data_names
    overlap_matrix <- matrix(nrow = length(go_ids), ncol = length(go_ids), dimnames = list(go_ids, go_ids))
    overlap_matrix <- .go_overlap(overlap_matrix, data_names)
    .go_independent(overlap_matrix)

}

.go_overlap <- function(go_matrix, go_intersections){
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

.go_independent <- function(overlap_matrix, percentage_overlap = 0.5){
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

#'@export
#'@title Annotate clusters with clusterProfiler
#'@param cluster_communities List of clusters.
#'@param organism_db Organism database to use for annotation.
#'@param universe Background list of identifiers to perform the overrepresentation test.
#'@param qvalueCutoff q-value cutoff.
#'@param pvalueCutoff p-value cutoff.
#'@param ont Ontology to perform the enrichment, one of BP, CC, MF or ALL.
#'@param pAdjustMethod Method to correct for multiple testing.
#'@param keyType Type of identifiers used as input.
annotate_clusterProfiler <- function(cluster_communities, organism_db = org.Hs.eg.db, universe, qvalueCutoff = 0.05,
                                    pvalueCutoff = 0.05, ont = "BP", pAdjustMethod = "fdr",
                                    keyType = "UNIPROT"){
    if(missing(universe)){
        universe <- unlist(cluster_communities)
    }

    enriched_terms <- lapply(seq_along(cluster_communities), function(cluster_unis_id){
        message(cluster_unis_id)
        cluster_unis <- cluster_communities[[cluster_unis_id]]
        enrichGO(gene = cluster_unis, universe = universe,
                    OrgDb = organism_db, ont = ont,
                    pAdjustMethod = pAdjustMethod, readable = TRUE,
                    qvalueCutoff = qvalueCutoff, pvalueCutoff = pvalueCutoff, keyType = keyType)
    })

    names(enriched_terms) <- names(cluster_communities)

    no_found <- sapply(enriched_terms, function(ann){
        dim(ann)[1] == 0
    })
    message(paste0("No enriched terms found for clusters:", names(enriched_terms)[no_found]))

    enriched_terms <- enriched_terms[!no_found]

    merged_results <- .merge_annotations_full(enriched_terms)
    merged_results$cluster_communities <- cluster_communities
    merged_results$universe <- universe
    merged_results
}

#'@export
#'@title Annotate clusters with gProfiler
#'@param cluster_communities List of clusters.
#'@param organism String of organism database to use for the overrepresentation test
#'@param universe Background list of identifiers to perform the overrepresentation test.
#'@param qvalueCutoff q-value cutoff.
#'@param pvalueCutoff p-value cutoff.
#'@param ont Ontology to perform the enrichment, one of BP, CC, MF or ALL.
#'@param pAdjustMethod Method to correct for multiple testing.
#'@param keyType Type of identifiers used as input.
annotate_gProfiler <- function(cluster_communities, organism = "hsapiens", universe,
                                    pvalueCutoff = 0.05, ont = "GO:BP", pAdjustMethod = "g_SCS",
                                    readable = TRUE, keyType = "UNIPROT"){
    if(missing(universe)){
        universe <- unlist(cluster_communities)
    }
    ont <- toupper(ont)
    if(!grepl("GO:", x = ont) & ont %in% c("BP", "CC", "MF")){
        ont <- paste0("GO:", ont)
    }
    gprofiler_results <- gost(cluster_communities,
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

.merge_annotations_full <- function(cluster_annotation){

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


#### Significance testing ####
#### Fold-change distribution in modules ####

.significance_statistic <- function(values){
    mean(values)/sd(values)
}

.significance_test_z <- function(fc_cluster, ctrs_filt, module_length,
                                min_cluster_num, nrep, rand.seed){
    fc_cluster <- fc_cluster[!is.na(fc_cluster)]
    ctrs_filt <- ctrs_filt[!is.na(ctrs_filt)]

    fc_cluster <- unique(fc_cluster)

    module_length <- length(fc_cluster)

    if(length(fc_cluster) < min_cluster_num | length(unique(fc_cluster)) < min_cluster_num){
        return(list(statistic = NA, p.value = NA, regulated = NA))
    }
    observed_statistic <- .significance_statistic(values = fc_cluster)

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

.significance_test_binomial <- function(fc_cluster = fc_cluster,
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

.extract_data <- function(cluster_annotation, keep_cluster, annotation_class = "clusterProfiler"){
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

.calculate_significant_modules <- function(cluster_membership, data_fc,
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

        #message(cluster_id)

        switch (test,
                "z.resampling" = {
                    test_results <- .significance_test_z(fc_cluster = fc_cluster,
                                                        ctrs_filt = ctrs_filt, module_length = module_length,
                                                        min_cluster_num = min_cluster_num, nrep = nrep, rand.seed = rand.seed)
                },
                "binomial" = {
                    test_results <- .significance_test_binomial(fc_cluster = fc_cluster,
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

.enrichGO_module_tests <- function(data_fc, data_names, annotation_results, test = "z.resampling",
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

        switch(test, "z.resampling" = {
            test_results <- .significance_test_z(fc_cluster = fc_cluster,
                                            ctrs_filt = contrast[data_names %in% unis_go],
                                            module_length = length(unis_p),
                                            nrep = nrep, rand.seed = rand.seed, min_cluster_num = min_length)
        }, "binomial"={
            test_results <- .significance_test_binomial(fc_cluster = fc_cluster,
                                            ctrs_filt = contrast[data_names %in% unis_go],
                                            module_length = length(unis_p),
                                            nrep = nrep, rand.seed = rand.seed, min_cluster_num = min_length)
        })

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
            data_names = paste(data_names[found_data], collapse = ";")
            # coverage_in_module = length(unis_p)/length(annotation_results$cluster_communities[[enriched_term[["Cluster"]]]])
        )
    })
    cluster_results <- do.call(rbind, cluster_results)
    cluster_results <- cluster_results[!is.na(cluster_results$p.value),]
    if(p.adjust.method == "independent_tests"){
        adj_pvals <- cluster_results$p.value * .independent_test_p_val_adjust(module_results = cluster_results,
                                                                             percentage_overlap = percentage_overlap)
        cluster_results$adj.p.value <- ifelse(adj_pvals > 1,  1, adj_pvals)
    } else{
        cluster_results$adj.p.value <- p.adjust(cluster_results$p.value, method = p.adjust.method)
    }

    cluster_results
}

.enrichGO_tests <- function(data_fc, data_names, annotation_results, test = "z.resampling",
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
        switch(test, "z.resampling"= {
            test_results <- .significance_test_z(fc_cluster = fc_cluster,
                                            ctrs_filt = contrast[data_names %in% unis_go],
                                            module_length = length(unis_p),
                                            nrep = nrep, rand.seed = rand.seed,
                                            min_cluster_num = min_length)
        }, "binomial" = {
            test_results <- .significance_test_binomial(fc_cluster = fc_cluster,
                                            ctrs_filt = contrast[data_names %in% unis_go],
                                            module_length = length(unis_p),
                                            nrep = nrep, rand.seed = rand.seed,
                                            min_cluster_num = min_length)
        })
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
        adj_pvals <- cluster_results$p.value * .independent_test_p_val_adjust(module_results = cluster_results,
                                                                             percentage_overlap = percentage_overlap)
        cluster_results$adj.p.value <- ifelse(adj_pvals > 1,  1, adj_pvals)
    } else{
        cluster_results$adj.p.value <- p.adjust(cluster_results$p.value, method = p.adjust.method)
    }
    cluster_results
}

#'@export
#'@title GO module analysis tests
#'@description Calculates significantly up and down-regulated modules and GO terms using a bootstrap test.
#'@param data_fc Data frame with the fold-change data
#'@param data_names Vector of data identifiers (uniprots) or string/integer that indicates the identifier column.
#'@param annotation_results Object result from the cluster annotation.
#'@param module_test Type of test to detect up/down-regulated modules
#'@param module_p.adjust.method Type of p-value correction method for module tests.
#'@param p.adjust.method Type of p-value correction for GO term analysis tests.
#'@param enrich_method Overrepresentation test used to annotate the data: gProfiler or clusterProfiler.
#'@param min_length Minimum length of module to perform the tests.
#'@param nrep Number of bootstrap samples to sample.
#'@param rand.seed Random seed to ensure reproducible results.
module_full_tests <- function(data_fc, data_names, annotation_results,
                            enrich_method = "gProfiler",
                            p.adjust.method = "fdr", min_length = 2,
                            nrep = 9999, rand.seed = 1234,
                            module_test = "z.resampling",
                            module_p.adjust.method = "fdr"){
    cluster_membership <- annotation_results$cluster_communities
    clus_keep <- sapply(cluster_membership, function(x){length(x) >= min_length})
    cluster_membership <- cluster_membership[clus_keep]

    annotation_results <- .extract_data(annotation_results, clus_keep, annotation_class = enrich_method)

    full_data <- lapply(seq_along(data_fc), function(contrast){

        message("Module")
        module_results <- .calculate_significant_modules(
            cluster_membership = cluster_membership, data_fc = data_fc[contrast],
            data_names = data_names, min_cluster_num = min_length, test = module_test,
            nrep = nrep, conf.level = 0.95, rand.seed = rand.seed,
            p.adjust.method = module_p.adjust.method)
        message("GO_Module")
        GO_module_results <- .enrichGO_module_tests(data_fc = data_fc[contrast], data_names = data_names,
                                  annotation_results = annotation_results, compare_mode = "allDetected",
                                  p.adjust.method = p.adjust.method, min_length = min_length,
                                  nrep = nrep, rand.seed = rand.seed, test = module_test)

        message("GO Network")
        GO_network_results <- .enrichGO_tests(data_fc = data_fc[contrast],
                                data_names = data_names,
                                annotation_results = annotation_results,
                                p.adjust.method = p.adjust.method, test = module_test,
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
