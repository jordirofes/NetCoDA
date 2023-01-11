
setClass("PPIdb", slots = list(
    PPIgraph = "ANY",
    PPIcommunities = "list",
    databaseInfo = "character",
    clusterFun = "character"
))
setClass("enrichData", slots = list(
    enrichResults = "data.frame",
    geneSets = "list",
    universe = "character",
    enrichSources = "character",
    enrichInfo = "character"
))

setClass("ProteoNetExp", slots = list(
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




#' @title Create a new ProteoNetExp object
#' @description Initialize a new ProteoNetExp object using quantitative
#'   proteomics data, group information and proteinIDs information as inputs.
#' @param assayData Data frame with normalized and log2 quantitative proteomics data.
#' @param phenoData Data frame with experimental group information.
#' @param featureData Data frame with protein ID information (UNIPROT IDs). If missing, assumes
#'   assayData rownames contains the proteinIDs.
#' @param uniprotCol If featureData is not missing, a character or numeric that
#'   indicates the column in the featureData with proteinIDs
#' @author Jordi Rofes
#' @return A ProteoNetExp object
#' @export
#' @importFrom SummarizedExperiment SummarizedExperiment
createProteoNetExp <- function(assayData, phenoData, featureData, uniprotCol){

    ### Quantitative data checks

    if(is(assayData, "data.frame")){
        is_num <- vapply(assayData, is.numeric, logical(1))
        if(!any(is_num)) stop("No quantitative data detected")
    }
    assayData <- assayData[is_num]

    ### Extracting Uniprot information from either assayData or featureData

    if(missing(featureData)){
        featureData <- data.frame("proteinIDs" = rownames(assayData))
    } else if (missing(uniprotCol)){
        stop("You must provide the Uniprot column name if you provide a featureData")
    } else {
        if(ncol(featureData) == 0) stop("The featureData is empty")
        if(length(uniprotCol) != 1) stop("The column identifier must be of length 1")
        if(is(uniprotCol, "character")){
            if(uniprotCol %in% colnames(featureData)){
                names(featureData)[names(featureData) == uniprotCol] <- "proteinIDs"
            } else stop("Provided Uniprot column not found in featureData")
        } else if(is(uniprotCol, "numeric")){
            if(!(uniprotCol >= 1 & uniprotCol <= ncol(featureData)))
            names(featureData)[names(featureData) == uniprotCol] <- "proteinIDs"
        } else{
            stop("Unidentified Uniprot column. It must be either a column name or index.")
        }
    }

    matched_phenodata <- vapply(phenoData, function(pd){
        all(colnames(assayData[is_num]) %in% pd)
    }, logical(1))
    if(!any(matched_phenodata)){
        warning("None of the phenoData variables matches with the columns in assayData.",
                "Are you sure the sample order matches the group variable?")}

    summ_exp <- SummarizedExperiment(
        assays = assayData,
        rowData = featureData,
        colData = phenoData
    )

    new("ProteoNetExp", experimentalData = summ_exp)
}

#'
#' @title Set a PPI database
#' @description Initializes a PPIdb object with an edgelist or igraph graph and adds it to the ProteoNetExp
#' @param object A ProteoNetExp object
#' @param PPIgraph An edgelist or an igraph object
#' @param databaseInfo A character or vector with information on the given PPIgraph
#' @author Jordi Rofes
#' @importFrom SummarizedExperiment rowData
#' @importFrom igraph subgraph V
#' @export
#'
setPPIdb <- function(object, PPIgraph, databaseInfo, keepUnmatched = TRUE){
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
    if(!any(keep)) stop("No Uniprots could be matched with the PPIgraph")

    object@PPIdb@PPIgraph <- subgraph(object@PPIdb@PPIgraph, vids = uniprots[keep])

    message(length(which(keep)), " out of ", length(keep),
            " (", round(length(which(keep))/length(keep) * 100, 2), "%)",
            " Uniprots were matched in the PPI network")
    rowData(object@experimentalData)$PPIdbDetected <- keep
    if(keepUnmatched){
        return(object)
    }
    object@experimentalData <- object@experimentalData[keep,]
    object
}
