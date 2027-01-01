#'@rdname NetCoDAExp
setClass("PPIdb", slots = list(
    PPIgraph = "ANY",
    PPIcommunities = "list",
    databaseInfo = "character",
    clusterFun = "character"
))
#'@rdname NetCoDAExp
setClass("enrichData", slots = list(
    enrichResults = "data.frame",
    geneSets = "list",
    universe = "character",
    enrichSources = "character",
    enrichInfo = "character"
))

#'@name NetCoDAExp
#'@title NetCoDAExp
#'@description The NetCoDAExp object that contains the experimental data, the
#'  protein-protein interaction network, the cluster data and the results from
#'  the NetCoDA workflow.
#'@param PPIgraph Protein-protein interaction igraph network
#'@param PPIcommunities Protein-protein interaction modules detected from the network
#'@param databaseInfo PPI database information added by the user
#'@param clusterFun Cluster function used to detect modules in the PPI network
#'@param object The NetCoDAExp object
#'@param contrast A vector of contrast names that match with the ones in the
#'  NetCoDAExp object to extract results from a subset of contrasts. If
#'  missing, retrieves all results from all contrasts
#'@param value Value assigned to the NetCoDAExp object
#'@param PPIcoverage Returns the protein coverage from the database
setClass("NetCoDAExp", slots = list(
    experimentalData = "SummarizedExperiment",
    PPIdb = "PPIdb",
    enrichData = "enrichData",
    contrastList = "list",
    processingInfo = "list"
))

setClass("contrastResults", slots = list(
    contrastName = "character",
    foldChanges = "numeric",
    contrastTests = "list",
    contrastSummary = "data.frame",
    contrastParams = "character"
))
#'@rdname NetCoDAExp
#' @importFrom igraph graph_from_edgelist simplify
PPIdb <- function(PPIgraph = matrix(nrow = 0, ncol = 2),
                  PPIcommunities = list(),
                  databaseInfo = "Undefined PPI network", clusterFun = "Undefined"){
    if(is(PPIgraph, "data.frame") | is(PPIgraph, "matrix")){
        PPIgraph <- graph_from_edgelist(as.matrix(PPIgraph), directed = FALSE)
    }
    PPIgraph <- simplify(PPIgraph)
    new("PPIdb", PPIgraph = PPIgraph, PPIcommunities = PPIcommunities,
        databaseInfo = databaseInfo, clusterFun = clusterFun)
}

setValidity("PPIdb", function(object) {
    if (is(object@PPIgraph, "igraph")){
        TRUE
    } else {
        "@PPIdb object must be an igraph or coercible to igraph"
    }
    if (length(object@clusterFun) != 1 | !is(object@clusterFun, "character")){"Invalid clusterFun"}
})




#' @title Create a new NetCoDAExp object
#' @description Initialize a new NetCoDAExp object using quantitative
#'   proteomics data, group information and proteinIDs information as inputs.
#' @param exp_assay Data frame with normalized and log2 quantitative proteomics data.
#' @param exp_colData Data frame with experimental group information.
#' @param exp_rowData Data frame with protein ID information (UNIPROT IDs). If missing, assumes
#'   assay rownames contains the proteinIDs.
#' @param uniprotCol If rowData is not missing, a character or numeric that
#'   indicates the column in the rowData with proteinIDs
#' @author Jordi Rofes
#' @return A NetCoDAExp object
#' @export
#' @importFrom SummarizedExperiment SummarizedExperiment colData rowData assay
createNetCoDAExp <- function(exp_assay, exp_colData, exp_rowData, uniprotCol){
    if(is(exp_assay, "SummarizedExperiment")){
        exp_colData <- colData(exp_assay)
        exp_rowData <- rowData(exp_assay)
        exp_assay <- assay(exp_assay)

        is_num <- vapply(exp_assay, is.numeric, logical(1))
        if(!any(is_num)) stop("No quantitative data detected")
    }
    ### Quantitative data checks

    if(is(exp_assay, "data.frame")){
        is_num <- vapply(exp_assay, is.numeric, logical(1))
        if(!any(is_num)) stop("No quantitative data detected")
    }
    exp_assay <- exp_assay[is_num]

    ### Extracting Uniprot information from either exp_assay or rowData

    if(missing(exp_rowData)){
        exp_rowData <- data.frame("proteinIDs" = rownames(exp_assay))
    } else if (missing(uniprotCol)){
        stop("You must provide the Uniprot column name if you provide a rowData")
    } else if(length(uniprotCol) == 1 && uniprotCol == "rownames"){
        exp_rowData$proteinIDs <- rownames(exp_assay)
    } else if(is(uniprotCol, "character") & length(uniprotCol) == nrow(exp_assay)){
        exp_rowData$proteinIDs <- uniprotCol
    } else{
        if(ncol(exp_rowData) == 0) stop("The rowData is empty")
        if(length(uniprotCol) != 1) stop("The column identifier must be of length 1")
        if(is(uniprotCol, "character")){
            if(uniprotCol %in% colnames(exp_rowData)){
                names(exp_rowData)[names(exp_rowData) == uniprotCol] <- "proteinIDs"
            } else stop("Provided Uniprot column not found in rowData")
        } else if(is(uniprotCol, "numeric")){
            if(!(uniprotCol >= 1 & uniprotCol <= ncol(exp_rowData)))
            names(exp_rowData)[names(exp_rowData) == uniprotCol] <- "proteinIDs"
        } else{
            stop("Unidentified Uniprot column. It must be either a column name or index.")
        }
    }

    matched_colData <- vapply(exp_colData, function(pd){
        all(colnames(exp_assay[is_num]) %in% pd)
    }, logical(1))
    if(!any(matched_colData)){
        warning("None of the colData variables matches with the columns in exp_assay.",
                "Are you sure the sample order matches the group variable?")}

    summ_exp <- SummarizedExperiment(
        assays = exp_assay,
        rowData = exp_rowData,
        colData = exp_colData
    )

    new("NetCoDAExp", experimentalData = summ_exp)
}

#'
#' @title Set a PPI database
#' @description Initializes a PPIdb object with an edgelist or igraph graph and adds it to the NetCoDAExp
#' @param object A NetCoDAExp object
#' @param PPIgraph An edgelist or an igraph object
#' @param databaseInfo A character or vector with information on the given PPIgraph
#' @param keep_largest A boolean indicating if isolated nodes should be removed
#' keeping the largest component of the graph
#' @author Jordi Rofes
#' @importFrom SummarizedExperiment rowData
#' @importFrom igraph subgraph V largest_component
#' @export
setPPIdb <- function(object, PPIgraph, databaseInfo, keep_largest = FALSE){
    if (missing(databaseInfo)){
        message("No metadata specified about the database")
        databaseInfo <- "Undefined PPI network"
    }
    object@PPIdb <- PPIdb(
        PPIgraph = PPIgraph,
        databaseInfo = databaseInfo
    )

    uniprots <- rowData(object@experimentalData)$proteinIDs
    keep <- uniprots %in% names(V(object@PPIdb@PPIgraph))

    keep_uniprots <- uniprots[keep]

    if(!any(keep)) stop("No Uniprots could be matched with the PPIgraph")

    object@PPIdb@PPIgraph <- subgraph(object@PPIdb@PPIgraph,
                                      vids = V(object@PPIdb@PPIgraph)[names(V(object@PPIdb@PPIgraph)) %in% keep_uniprots])

    message(length(which(keep)), " out of ", length(keep),
            " (", round(length(which(keep))/length(keep) * 100, 2), "%)",
            " Uniprots were matched in the PPI network")

    if(keep_largest){
        object@PPIdb@PPIgraph <- largest_component(object@PPIdb@PPIgraph)

        keep <- uniprots %in% names(V(object@PPIdb@PPIgraph))

        message(length(which(keep)), " out of ", length(keep),
                " (", round(length(which(keep))/length(keep) * 100, 2), "%)",
                " Uniprots were matched in the PPI network (largest component)")
    }

    rowData(object@experimentalData)$PPIdbDetected <- keep
    object
}
