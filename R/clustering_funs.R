#' @title Set a clustering method
#' @description Applies a clustering algorithm function to the PPIdb-PPIgraph Adds a clustering list to the NetCoDAExp-PPI
#'
#' @param object A NetCoDAExp object
#' @param clusterFun A character that indicates the clustering method InfomapsIgraph, InfomapsWeb or Leiden;
#'   a function with a graph argument to apply the clustering to the network; or a named list with the clustering
#'   information where all ids match a vertex ID of the network.
#' @param funName A string that indicates the name of the function applied for the clustering
#' @param ... Extra params used by the function given in clusterFun. See the See
#'   Also section for more information.
#' @author Jordi Rofes
#' @importFrom SummarizedExperiment rowData
#' @importFrom igraph subgraph V cluster_leiden cluster_infomap
#' @seealso See the documentation for the different clustering functions already
#'   available \code{\link{cluster_leiden}},
#'   \code{\link{infomaps_website_clustering}}, \code{\link{cluster_infomap}}.
#' @export
setGeneric("setClustering", function(object, clusterFun, ...){
    standardGeneric("setClustering")
})

#'@rdname setClustering
#' @importFrom igraph communities V
setMethod("setClustering", signature = c("NetCoDAExp", "function"),
          function(object, clusterFun, ...){
    cluster_dt <- do.call(clusterFun,
                          args = list(graph = object@PPIdb@PPIgraph, ...))
    if (is(cluster_dt, "communities")){
        clu_communities <- as(communities(cluster_dt), "list")
        names(clu_communities) <- paste0("CL", seq_along(clu_communities))
        object@PPIdb@PPIcommunities <- clu_communities
    } else if (is(cluster_dt, "list")){
        if (all(unlist(cluster_dt) %in% names(V(object@PPIdb@PPIgraph)))){
            object@PPIdb@PPIcommunities <- cluster_dt
        } else {
            stop("Some clustering IDs do not match graph IDs")
        }
    } else {
        stop("Unrecognized function results")
    }
    message(length(object@PPIdb@PPIcommunities), " communities found")
    validObject(object)
    object
})

#'@rdname setClustering
setMethod("setClustering", signature = c("NetCoDAExp", "character"),
          function(object, clusterFun = c("Leiden",
                                          "InfomapsWeb",
                                          "InfomapsIgraph"), ...){
    clusterFun <- match.arg(clusterFun)
    fun <- switch(clusterFun,
                  "Leiden" = cluster_leiden,
                  "InfomapsWeb" = infomaps_website_clustering,
                  "InfomapsIgraph" = cluster_infomap,
                  stop("Unrecognized clusterFun name"))
    clusterFun(object) <- clusterFun
    setClustering(object, fun, ...)
})

#'@rdname setClustering
setMethod("setClustering", signature = c("NetCoDAExp", "list"),
          function(object, clusterFun, funName = "Custom Clustering", ...){
    if (all(unlist(clusterFun) %in% names(V(object@PPIdb@PPIgraph)))){
        if(is.null(names(clusterFun))){
            names(clusterFun) <- paste0("CL", seq_along(clusterFun))
        }
        object@PPIdb@PPIcommunities <- clusterFun
    } else stop("Some clustering IDs do not match graph IDs")
    clusterFun(object) <- funName
    message(length(object@PPIdb@PPIcommunities), " communities found")

    validObject(object)
    object
})

#'@importFrom igraph as_edgelist
.infomap_table <- function(graph, weights = 1){
    if(is(graph, class2 = "igraph")){
        graph <- as.data.frame(as_edgelist(graph))
    }
    colnames(graph) <- c("prot1", "prot2")
    uni_unique <- unique(c(graph$prot1, graph$prot2))
    uni_list <- seq_along(uni_unique)
    names(uni_list) <- uni_unique

    list("infomap_data" = data.frame(protein1 = uni_list[graph$prot1],
                                     protein2 = uni_list[graph$prot2],
                                     weight = weights),
         "dictionary" = uni_list)
}

.infomap_2_communities <- function(clu_object, dictionary){
    clu_object <- do.call(rbind, clu_object)

    membership_vect <- clu_object[,2]

    names(membership_vect) <- sapply(clu_object[,1], function(idx){
        names(dictionary)[dictionary == idx]
    })
    membership_vect
    # cluster_info_web <- lapply(unique(clu_object[,2]), function(x){
    #     clustered_prots[clu_object[,2] == x]
    # })
    # names(cluster_info_web) <- seq_along(cluster_info_web)
    # cluster_info_web
}

#'@export
#'@title Infomaps Website Clustering
#'@description Calls the python package infomaps through reticulate and generates a clustering partition from a graph.
#'@param graph An igraph object or a data.frame with an edgelist
#'@inheritParams modulePPIanalysis
#'@param num_trials Number of repetitions of the infomap clustering.
#'@importFrom reticulate source_python
#'@importFrom igraph create.communities V
infomaps_website_clustering <- function(graph, weights = 1,
                                        rand.seed = 123, num_trials = 100){
    source_python(system.file("python", "Python_Infomaps.py", package = "NetCoDA"))
    to_infomap <- .infomap_table(graph, weights)
    infomap_input <- to_infomap$infomap_data

    infomap_results <- calculate_infomap(infomap_input, rand.seed, num_trials)
    cluster_communities <- .infomap_2_communities(infomap_results, to_infomap$dictionary)
    create.communities(graph, cluster_communities[names(V(graph))])
}
