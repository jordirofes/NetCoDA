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
#'@importFrom utils combn
#'@importFrom igraph graph_from_data_frame delete.edges E subgraph.edges add.edges get.edge.attribute communities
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
