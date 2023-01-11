#'@export
setGeneric("clusterFun<-", function(object, value){
    standardGeneric("clusterFun<-")
})
setReplaceMethod("clusterFun", signature = c("ProteoNetExp"), function(object, value){
    object@PPIdb@clusterFun <- value
    object
})

#####


#'@export
setGeneric("PPIgraph", function(object){
    standardGeneric("PPIgraph")
})
setMethod("PPIgraph", signature = c("ProteoNetExp"), function(object){
    object@PPIdb@PPIgraph
})

#####


#'@export
setGeneric("PPIcommunities", function(object){
    standardGeneric("PPIcommunities")
})
setMethod("PPIcommunities", signature = c("ProteoNetExp"), function(object){
    object@PPIdb@PPIcommunities
})

#####

#'@export
setGeneric("experimentalData", function(object){
    standardGeneric("experimentalData")
})
setMethod("experimentalData", signature = c("ProteoNetExp"), function(object){
    object@experimentalData
})


#####

#'@export
setGeneric("enrichResults", function(object){
    standardGeneric("enrichResults")
})
setMethod("enrichResults", signature = c("ProteoNetExp"), function(object){
    object@enrichData@enrichResults
})

#####

#'@export
setGeneric("contrastSummary", function(object, contrast){
    standardGeneric("contrastSummary")
})
setMethod("contrastSummary", signature = c("ProteoNetExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    lapply(object@contrastList[contrastName(object) %in% contrast], function(ctrs){ctrs@contrastSummary})
})
setMethod("contrastSummary", signature = c("ProteoNetExp", "missing"), function(object, contrast){
    lapply(object@contrastList, function(ctrs){ctrs@contrastSummary})
})

setMethod("contrastSummary", signature = c("contrastResults"), function(object){
    object@contrastSummary
})

#####

#'@export
setGeneric("contrastResults", function(object, contrast){
    standardGeneric("contrastResults")
})
setMethod("contrastResults", signature = c("ProteoNetExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    object@contrastList[contrastName(object) %in% contrast]
})
setMethod("contrastResults", signature = c("ProteoNetExp", "missing"), function(object, contrast){
    object@contrastList
})

#####

#'@export
setGeneric("contrastName", function(object, contrast){
    standardGeneric("contrastName")
})
setMethod("contrastName", signature = c("ProteoNetExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    contrastNames <- sapply(object@contrastList, function(ctrs){ctrs@contrastName})
    contrastNames[contrastNames %in% contrast]
})
setMethod("contrastName", signature = c("ProteoNetExp", "missing"), function(object, contrast){
    sapply(object@contrastList, function(ctrs){ctrs@contrastName})
})

setMethod("contrastName", signature = c("contrastResults"), function(object){
    object@contrastName
})

####

#'@export
setGeneric("foldChanges", function(object, contrast){
    standardGeneric("foldChanges")
})
setMethod("foldChanges", signature = c("ProteoNetExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    lapply(object@contrastList[contrastName(object) %in% contrast], function(ctrs){ctrs@foldChanges})
})
setMethod("foldChanges", signature = c("ProteoNetExp", "missing"), function(object, contrast){
    lapply(object@contrastList, function(ctrs){ctrs@foldChanges})
})

setMethod("foldChanges", signature = c("contrastResults"), function(object){
    object@foldChanges
})

#####

#'@export
setGeneric("contrastTests", function(object, contrast){
    standardGeneric("contrastTests")
})
setMethod("contrastTests", signature = c("ProteoNetExp", "character"), function(object, contrast){
    contrast <- gsub(pattern = " ", replacement = "", x = contrast)
    lapply(object@contrastList[contrastName(object) %in% contrast], function(ctrs){ctrs@contrastTests})
})
setMethod("contrastTests", signature = c("ProteoNetExp", "missing"), function(object, contrast){
    lapply(object@contrastList, function(ctrs){ctrs@contrastTests})
})

setMethod("contrastTests", signature = c("contrastResults"), function(object){
    object@contrastTests
})
