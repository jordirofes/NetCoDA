
#'@rdname NetCoDAExp
#'@export
setGeneric("experimentalData", function(object){
    standardGeneric("experimentalData")
})

#'@rdname NetCoDAExp
setMethod("experimentalData", signature = "NetCoDAExp", function(object){
    object@experimentalData
})
#############

#' @importMethodsFrom SummarizedExperiment assay
#' @export
setMethod("assay", signature(x = "NetCoDAExp"), function(x, i = 1, withDimnames = TRUE, ...){
    out <- x@experimentalData@assays@data[[i]]
    if (withDimnames) {
        dimnames(out) <- dimnames(x)
    }
    out
})

#############

#' @importMethodsFrom SummarizedExperiment colData
#' @export
setMethod("colData", signature(x = "NetCoDAExp"), function(x){
    x@experimentalData@colData
})

#############

#' @importMethodsFrom SummarizedExperiment rowData
#' @export
setMethod("rowData", signature(x = "NetCoDAExp"), function(x, use.names = TRUE, ...){
    mcols(x@experimentalData, use.names = use.names, ...)
})

#############

#'@rdname NetCoDAExp
#'@export
setGeneric("clusterFun<-", function(object, value){
    standardGeneric("clusterFun<-")
})
#'@rdname NetCoDAExp
setReplaceMethod("clusterFun", signature = c("NetCoDAExp"), function(object, value){
    object@PPIdb@clusterFun <- value
    object
})

#####

#'@rdname NetCoDAExp
#'@export
setGeneric("PPIgraph", function(object){
    standardGeneric("PPIgraph")
})
#'@rdname NetCoDAExp
setMethod("PPIgraph", signature = c("NetCoDAExp"), function(object){
    object@PPIdb@PPIgraph
})

#####

#'@rdname NetCoDAExp
#'@export
setGeneric("PPIcommunities", function(object){
    standardGeneric("PPIcommunities")
})
#'@rdname NetCoDAExp
setMethod("PPIcommunities", signature = c("NetCoDAExp"), function(object){
    object@PPIdb@PPIcommunities
})

#####
#'@rdname NetCoDAExp
#'@export
setGeneric("enrichResults", function(object){
    standardGeneric("enrichResults")
})
#'@rdname NetCoDAExp
setMethod("enrichResults", signature = c("NetCoDAExp"), function(object){
    object@enrichData@enrichResults
})

#####
#'@rdname NetCoDAExp
#'@export
setGeneric("contrastSummary", function(object, contrast){
    standardGeneric("contrastSummary")
})
#'@rdname NetCoDAExp
setMethod("contrastSummary", signature = c("NetCoDAExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    lapply(object@contrastList[contrastName(object) %in% contrast], function(ctrs){ctrs@contrastSummary})
})
#'@rdname NetCoDAExp
setMethod("contrastSummary", signature = c("NetCoDAExp", "missing"), function(object, contrast){
    lapply(object@contrastList, function(ctrs){ctrs@contrastSummary})
})
#'@rdname NetCoDAExp
setMethod("contrastSummary", signature = c("contrastResults"), function(object){
    object@contrastSummary
})

#####
#'@rdname NetCoDAExp
#'@export
setGeneric("contrastResults", function(object, contrast){
    standardGeneric("contrastResults")
})
#'@rdname NetCoDAExp
setMethod("contrastResults", signature = c("NetCoDAExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    object@contrastList[contrastName(object) %in% contrast]
})
#'@rdname NetCoDAExp
setMethod("contrastResults", signature = c("NetCoDAExp", "missing"), function(object, contrast){
    object@contrastList
})

#####
#'@rdname NetCoDAExp
#'@export
setGeneric("contrastName", function(object, contrast){
    standardGeneric("contrastName")
})
#'@rdname NetCoDAExp
setMethod("contrastName", signature = c("NetCoDAExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    contrastNames <- sapply(object@contrastList, function(ctrs){ctrs@contrastName})
    contrastNames[contrastNames %in% contrast]
})
#'@rdname NetCoDAExp
setMethod("contrastName", signature = c("NetCoDAExp", "missing"), function(object, contrast){
    sapply(object@contrastList, function(ctrs){ctrs@contrastName})
})
#'@rdname NetCoDAExp
setMethod("contrastName", signature = c("contrastResults"), function(object){
    object@contrastName
})

####
#'@rdname NetCoDAExp
#'@export
setGeneric("foldChanges", function(object, contrast){
    standardGeneric("foldChanges")
})
#'@rdname NetCoDAExp
setMethod("foldChanges", signature = c("NetCoDAExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    lapply(object@contrastList[contrastName(object) %in% contrast], function(ctrs){ctrs@foldChanges})
})
#'@rdname NetCoDAExp
setMethod("foldChanges", signature = c("NetCoDAExp", "missing"), function(object, contrast){
    lapply(object@contrastList, function(ctrs){ctrs@foldChanges})
})
#'@rdname NetCoDAExp
setMethod("foldChanges", signature = c("contrastResults"), function(object){
    object@foldChanges
})

#####
#'@rdname NetCoDAExp
#'@export
setGeneric("contrastTests", function(object, contrast){
    standardGeneric("contrastTests")
})
#'@rdname NetCoDAExp
setMethod("contrastTests", signature = c("NetCoDAExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    lapply(object@contrastList[contrastName(object) %in% contrast], function(ctrs){ctrs@contrastTests})
})
#'@rdname NetCoDAExp
setMethod("contrastTests", signature = c("NetCoDAExp", "missing"), function(object, contrast){
    lapply(object@contrastList, function(ctrs){ctrs@contrastTests})
})
#'@rdname NetCoDAExp
setMethod("contrastTests", signature = c("contrastResults"), function(object){
    object@contrastTests
})

#'@rdname NetCoDAExp
#'@export
setGeneric("PPIcoverage", function(object){
    standardGeneric("PPIcoverage")
})

#'@rdname NetCoDAExp
setMethod("PPIcoverage",signature = c("NetCoDAExp"), function(object){
    found_in_db <- rowData(experimentalData(object))$PPIdbDetected
    if(is.null(found_in_db)){stop("No database detected.")}
    print(paste0(round(sum(found_in_db)/length(found_in_db), 2)*100, "% of ",
           length(found_in_db), " proteins"))
    return(c("Total_Proteins" = length(found_in_db), "Detected" = sum(found_in_db)))
})
