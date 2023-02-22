#'@export
#'@title GO term simplification
#'@description Filters the list of significant GO for each module by creating a GO hierachy network
#'and keeping all leaf nodes (unspecific) or root nodes (specific).
#'@inheritParams setPPIdb
#'@param ontology The ontology used in the analysis: bp, cc or mf.
#'@param goType The type of GO to keep: `specific` or `general`.
#'@param contrast An optional character vector giving the contrasts to apply the
#'  filter. By default, filters all contrasts.
#'@importFrom igraph graph_from_graphnel
#'@importFrom AnnotationDbi makeGOGraph
simplify_contrast_summaries <- function(object, ontology = "bp", goType = "specific", contrast){
    switch(goType,
           "specific" = {goType <- "in"},
           "general" = {goType <- "out"})
    ontology <- gsub("^GO:", replacement = "", x = ontology)
    ontology <- tolower(ontology)

    go_network <- makeGOGraph(ontology)
    go_network <- graph_from_graphnel(go_network)

    if(missing(contrast)){ contrast <- contrastName(object)}

    id <- which(contrastName(object) %in% contrast)
    if(!length(id)){ stop("No valid contrasts found")}
    for(i in id){
        object@contrastList[[i]]@contrastSummary <- .simplify_contrast_summary(
            contrast_summary = object@contrastList[[i]]@contrastSummary,
            ontology = ontology, goType = goType, go_network = go_network
        )
    }
    validObject(object)
    object
}

.simplify_contrast_summary <- function(contrast_summary, ontology = "bp",
                                       goType = "specific",
                                       go_network = go_network){
    contrast_summary_filt <- lapply(unique(contrast_summary$moduleID), function(module){
        module_data <- contrast_summary[contrast_summary$moduleID == module,]
        specific_go <- .simplify_go_vector(go_vector = module_data$termID, ontology = ontology,
                                           go_type = goType, go_network = go_network)
        module_data[module_data$termID %in% specific_go,]
    })
    do.call(rbind, contrast_summary_filt)
}

#'@importFrom igraph V graph_from_graphnel subgraph degree
#'@importFrom AnnotationDbi makeGOGraph
.simplify_go_vector <- function(go_vector, ontology, go_type, go_network){
    if(missing(go_network)){
        go_network <- makeGOGraph(ontology)
        go_network <- graph_from_graphnel(go_network)
    }
    go_vector <- go_vector[go_vector %in% names(V(go_network))]
    filtered_graph <- subgraph(go_network, vids = go_vector)
    degree_dist <- degree(filtered_graph, mode = go_type)
    names(degree_dist)[degree_dist == min(degree_dist)]
}

#'@title Regenerate contrast summaries
#'@description Regenerates the summary data if a filter has been applied
#'@inheritParams modulePPIanalysis
#'@param keepNonSig Boolean that indicates if non-significant GO terms will be keep.
#'@export
regenerate_contrast_summaries <- function(object, contrasts, pValueThreshold = 0.05, keepNonSig = FALSE){
    if(missing(contrasts)){ contrasts <- contrastName(object)}

    ctrs_ids <- which(contrastName(object) %in% contrasts)

    for(id in ctrs_ids){
        object@contrastList[[id]]@contrastSummary <- .contrast_results_summary(contrast_tests = object@contrastList[[id]]@contrastTests,
                                                                            pValueThreshold = pValueThreshold, keepNonSig = keepNonSig)
    }

}

.contrast_results_summary <- function(contrast_tests, pValueThreshold, keepNonSig = FALSE){
    go_module_res <- contrast_tests$termModuleResults
    go_module_res$isSig <- go_module_res$adj.p.value <= pValueThreshold & !is.na(go_module_res$adj.p.value)

    module_res <- contrast_tests$moduleResults
    module_res$isSig <- module_res$adj.p.value <= pValueThreshold & !is.na(module_res$adj.p.value)

    go_res <- contrast_tests$termResults
    go_res$isSig <- go_res$adj.p.value <= pValueThreshold & !is.na(go_res$adj.p.value)

    module_dict <- seq_len(nrow(module_res))
    names(module_dict) <- module_res$moduleID

    go_dict <- seq_len(nrow(go_res))
    names(go_dict) <- go_res$termID

    contrast_summary <- go_module_res[c("contrastName", "moduleID",
                                        "termSource", "termID",
                                        "termDescription")]
    module_merge <- module_res[module_dict[go_module_res$moduleID],]
    go_merge <- go_res[go_dict[go_module_res$termID],]

    selected_results <- lapply(c("isSig", "regulated", "meanFC", "adj.p.value"), function(sel_col){
        cbind(module_merge[sel_col], go_merge[sel_col], go_module_res[sel_col])
    })
    selected_results <- do.call(cbind, selected_results)
    selected_results
    contrast_summary[c("Module.isSig", "Term.isSig", "ModuleTerm.isSig",
            "Module.regulated", "Term.regulated", "ModuleTerm.regulated",
            "Module.meanFC", "Term.meanFC", "ModuleTerm.meanFC",
            "Module.adj.p.value", "Term.adj.p.value", "ModuleTerm.adj.p.value",
            "proteinIDs")] <- cbind(selected_results,
                                    go_module_res["proteinIDs"])

    if(keepNonSig){
        return(contrast_summary)
    } else{
        keep <- apply(contrast_summary[c("Module.isSig", "Term.isSig",
                                         "ModuleTerm.isSig")], 1, any)
        return(contrast_summary[keep,])
    }
}

#' @export
#'@title Contrast summaries filter
#'@description Filters module terms in the contrast summary data.frame of
#'  selected/all contrasts depending on a logical expression from the
#'  Module/Term/ModuleTerm tests to reduce the number of plots. The filter
#'@inheritParams setPPIdb
#'@inheritParams simplify_contrast_summaries
#'@param sigExpression A logical expression using some/all variable names
#'  Module, Term and/or ModuleTerm. See the examples.
#'
filter_contrast_summaries <- function(object, sigExpression, contrast){
    if(missing(contrast)){ contrast <- contrastName(object)}

    id <- which(contrastName(object) %in% contrast)

    substitute(sigExpression)

    if(!length(id)){ stop("No valid contrasts found")}
    if(is(sigExpression, "call") || is(sigExpression, "name")){
        for(i in id){
            object@contrastList[[i]]@contrastSummary <-.filter_contrast_summary(
                contrast_summary = object@contrastList[[i]]@contrastSummary,
                sigExpression = substitute(sigExpression)
            )
        }
    } else if(is(sigExpression, "character")){
        for(i in id){
            object@contrastList[[i]]@contrastSummary <-.filter_contrast_summary(
                contrast_summary = object@contrastList[[i]]@contrastSummary,
                sigExpression = sigExpression
            )
        }
    } else{stop("Invalid sigExpression")}

    validObject(object)
    object
}

.filter_contrast_summary <- function(contrast_summary, sigExpression){
    if(!is(sigExpression, "call") & !is(sigExpression, "name") & !is(sigExpression, "character")){
        stop("sigExpression must be an expression or character",
             " using Module, Term and ModuleTerm")}
    sig_data <- contrast_summary[paste0(c("Module", "Term", "ModuleTerm"),
                                        ".isSig")]
    names(sig_data) <- gsub(pattern = ".isSig", replacement = "",
                            names(sig_data))
    if(is(sigExpression, "character")){
        keep <- eval(expr = parse(text = sigExpression), envir = sig_data)
    } else{
        keep <- eval(expr = sigExpression, envir = sig_data)
    }
    contrast_summary[keep,]
}
