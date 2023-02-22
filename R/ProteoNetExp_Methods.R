#'@rdname ProteoNetExp
#'@export
setGeneric("clusterFun<-", function(object, value){
    standardGeneric("clusterFun<-")
})
#'@rdname ProteoNetExp
setReplaceMethod("clusterFun", signature = c("ProteoNetExp"), function(object, value){
    object@PPIdb@clusterFun <- value
    object
})

#####

#'@rdname ProteoNetExp
#'@export
setGeneric("PPIgraph", function(object){
    standardGeneric("PPIgraph")
})
#'@rdname ProteoNetExp
setMethod("PPIgraph", signature = c("ProteoNetExp"), function(object){
    object@PPIdb@PPIgraph
})

#####

#'@rdname ProteoNetExp
#'@export
setGeneric("PPIcommunities", function(object){
    standardGeneric("PPIcommunities")
})
#'@rdname ProteoNetExp
setMethod("PPIcommunities", signature = c("ProteoNetExp"), function(object){
    object@PPIdb@PPIcommunities
})

#####
#'@rdname ProteoNetExp
#'@export
setGeneric("experimentalData", function(object){
    standardGeneric("experimentalData")
})
#'@rdname ProteoNetExp
setMethod("experimentalData", signature = c("ProteoNetExp"), function(object){
    object@experimentalData
})


#####
#'@rdname ProteoNetExp
#'@export
setGeneric("enrichResults", function(object){
    standardGeneric("enrichResults")
})
#'@rdname ProteoNetExp
setMethod("enrichResults", signature = c("ProteoNetExp"), function(object){
    object@enrichData@enrichResults
})

#####
#'@rdname ProteoNetExp
#'@export
setGeneric("contrastSummary", function(object, contrast){
    standardGeneric("contrastSummary")
})
#'@rdname ProteoNetExp
setMethod("contrastSummary", signature = c("ProteoNetExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    lapply(object@contrastList[contrastName(object) %in% contrast], function(ctrs){ctrs@contrastSummary})
})
#'@rdname ProteoNetExp
setMethod("contrastSummary", signature = c("ProteoNetExp", "missing"), function(object, contrast){
    lapply(object@contrastList, function(ctrs){ctrs@contrastSummary})
})
#'@rdname ProteoNetExp
setMethod("contrastSummary", signature = c("contrastResults"), function(object){
    object@contrastSummary
})

#####
#'@rdname ProteoNetExp
#'@export
setGeneric("contrastResults", function(object, contrast){
    standardGeneric("contrastResults")
})
#'@rdname ProteoNetExp
setMethod("contrastResults", signature = c("ProteoNetExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    object@contrastList[contrastName(object) %in% contrast]
})
#'@rdname ProteoNetExp
setMethod("contrastResults", signature = c("ProteoNetExp", "missing"), function(object, contrast){
    object@contrastList
})

#####
#'@rdname ProteoNetExp
#'@export
setGeneric("contrastName", function(object, contrast){
    standardGeneric("contrastName")
})
#'@rdname ProteoNetExp
setMethod("contrastName", signature = c("ProteoNetExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    contrastNames <- sapply(object@contrastList, function(ctrs){ctrs@contrastName})
    contrastNames[contrastNames %in% contrast]
})
#'@rdname ProteoNetExp
setMethod("contrastName", signature = c("ProteoNetExp", "missing"), function(object, contrast){
    sapply(object@contrastList, function(ctrs){ctrs@contrastName})
})
#'@rdname ProteoNetExp
setMethod("contrastName", signature = c("contrastResults"), function(object){
    object@contrastName
})

####
#'@rdname ProteoNetExp
#'@export
setGeneric("foldChanges", function(object, contrast){
    standardGeneric("foldChanges")
})
#'@rdname ProteoNetExp
setMethod("foldChanges", signature = c("ProteoNetExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    lapply(object@contrastList[contrastName(object) %in% contrast], function(ctrs){ctrs@foldChanges})
})
#'@rdname ProteoNetExp
setMethod("foldChanges", signature = c("ProteoNetExp", "missing"), function(object, contrast){
    lapply(object@contrastList, function(ctrs){ctrs@foldChanges})
})
#'@rdname ProteoNetExp
setMethod("foldChanges", signature = c("contrastResults"), function(object){
    object@foldChanges
})

#####
#'@rdname ProteoNetExp
#'@export
setGeneric("contrastTests", function(object, contrast){
    standardGeneric("contrastTests")
})
#'@rdname ProteoNetExp
setMethod("contrastTests", signature = c("ProteoNetExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    lapply(object@contrastList[contrastName(object) %in% contrast], function(ctrs){ctrs@contrastTests})
})
#'@rdname ProteoNetExp
setMethod("contrastTests", signature = c("ProteoNetExp", "missing"), function(object, contrast){
    lapply(object@contrastList, function(ctrs){ctrs@contrastTests})
})
#'@rdname ProteoNetExp
setMethod("contrastTests", signature = c("contrastResults"), function(object){
    object@contrastTests
})

#'@rdname ProteoNetExp
#'@export
setGeneric("PPIcoverage", function(object){
    standardGeneric("PPIcoverage")
})

#'@rdname ProteoNetExp
setMethod("PPIcoverage",signature = c("ProteoNetExp"), function(object){
    found_in_db <- rowData(experimentalData(object))$PPIdbDetected
    if(is.null(found_in_db)){stop("No database detected.")}
    paste0(round(sum(found_in_db)/length(found_in_db), 2)*100, "% of ", length(found_in_db), " proteins")
})
