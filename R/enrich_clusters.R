#'@name annotate_clusters
#'@title Functions for PPI cluster enrichment analysis
#'@inheritParams setPPIdb
#'@param organismDB Organism database to use for annotation. For gProfiler see
#'  \code{\link{gost}} and for clusterProfiler see \code{\link{AnnotationDb-class}}.
#'@param universe Background list of identifiers to perform the
#'  overrepresentation test. By default uses all network matched proteins
#'@param pValueCutoff p-value cutoff.
#'@param enrichFun Function to perform the overrepresentation analysis (ORA)
#'  test. One of gProfiler2 or clusterProfiler
#'@param ontology Ontology to perform the enrichment. Usually one of BP, CC or MF. Go
#'  to the See Also for more available options.
#'@param pAdjustMethod Method to correct for multiple testing. Go to the See
#'  Also section for more available correction methods.
#'
#'@param ... Other parameters available in enrichGO, enrichKEGG, enrichDO and enrichWP for GO, KEGG, DO,
#'pathway enrichment methods; gost for gProfiler2; or other custom parameters for the custom enrichment
#'function.
#'@seealso For more ontology sources and pAdjust Methods: for gProfiler see
#'  \code{\link{gost}} and for clusterProfiler see \code{\link{enrichGO}}.
#'@export
#'@importFrom stats p.adjust.methods
enrichPPIclusters <- function(object, enrichMethod = "gProfiler2",
                        enrichFun, organismDB = "hsapiens",
                        ontology = if(enrichMethod == "gProfiler2") .gProfiler_sources else .clusterProfiler_sources,
                        pAdjustMethod = if(enrichMethod == "gProfiler2") .gProfiler_pvalue_methods else p.adjust.methods,
                        pValueCutoff = 0.05, universe, minN = 0, ...){

    cluster_communities <- object@PPIdb@PPIcommunities
    cluster_communities <- cluster_communities[lengths(cluster_communities) >= minN]

    enrichMethod <- match.arg(enrichMethod, choices = c("gProfiler2", "GO", "KEGG",
                                                        "DO", "pathway", "custom"))
    pAdjustMethod <- match.arg(pAdjustMethod)


    enrich_arg_list <- list(cluster_communities = cluster_communities,
                            pAdjustMethod = pAdjustMethod,
                            pValueCutoff = pValueCutoff, ...)
    enrich_arg_list$fun_id <- enrichMethod

    if(enrichMethod %in% c("GO", "gProfiler2")){
        ontology <- match.arg(ontology)
        enrich_arg_list <- c(enrich_arg_list,
                             list(
                                organismDB = organismDB,
                                ontology = ontology
                            ))
    } else{
        enrich_arg_list <- c(enrich_arg_list,
                            list(
                                organismDB = organismDB,
                                ontology = "custom"
                            ))
    }

    if(!enrichMethod %in% c("custom", "gProfiler2")){
        fun <- switch(enrichMethod,
                      "GO" = enrichGO,
                      "KEGG" = enrichKEGG,
                      "DO" = enrichDO,
                      "pathway" = enrichPathway,
                      NULL)
        enrich_arg_list$fun <- fun
    }

    if(enrichMethod %in% c("GO", "KEGG", "DO", "pathway")){
        if(!is(organismDB, "OrgDb")){
            if(!any(rownames(installed.packages()) == organismDB) | !grepl(pattern = ".db$", organismDB)){
                stop("Given organism database is not installed or incorrect")
            }
        }
    }

    enrich_fun <- switch(enrichMethod,
                         "gProfiler2" = ".annotate_gProfiler",
                         "GO" = ".annotate_clusterProfiler",
                         "KEGG" = ".annotate_clusterProfiler",
                         "DO" = ".annotate_clusterProfiler",
                         "pathway" = ".annotate_clusterProfiler",
                         "custom" = ".annotate_custom",
                         stop("Unrecognized enrichment function. Must be gProfiler2, GO, KEGG, DO, pathway, or custom"))

    if(missing(universe)){
        enrich_arg_list$universe <- names(V(object@PPIdb@PPIgraph))
    } else{
        enrich_arg_list$universe <- universe
    }
    object@enrichData <- do.call(enrich_fun,
        args = enrich_arg_list)
    validObject(object)
    object
}

.gProfiler_pvalue_methods <- c("g_SCS", "gSCS",
                               "fdr", "false_discovery_rate",
                               "bonferroni", "analytical")
.gProfiler_sources <- c("BP", "MF", "CC","GO:BP", "GO:MF", "GO:CC",
                        "KEGG", "REAC", "TF", "MIRNA",
                        "CORUM", "HP", "HPA", "WP")
.clusterProfiler_sources <- c("BP", "MF", "CC", "ALL")

#'@importFrom clusterProfiler enrichGO
.annotate_clusterProfiler <- function(cluster_communities, fun, organismDB,
                                    universe, qvalueCutoff = 0.05,
                                    pValueCutoff = 0.05, ontology,
                                    pAdjustMethod = "fdr", fun_id,
                                    keyType = "UNIPROT", ...){
    enrich_args <- list(universe = universe,
                        pAdjustMethod = pAdjustMethod,
                        pvalueCutoff = pValueCutoff, keyType = keyType,
                        qvalueCutoff = qvalueCutoff, ... = ...)
    if(fun_id %in% c("GO")){
        enrich_args$ont <- ontology
        enrich_args$readable <- TRUE
        enrich_args$OrgDb <- organismDB
    }

    if(missing(universe)){
        universe <- unlist(cluster_communities, use.names = FALSE)
    }
    enriched_terms <- lapply(cluster_communities, function(clu_ids){
        enrich_args$gene <- clu_ids
        do.call(fun, enrich_args)
    })


    names(enriched_terms) <- names(cluster_communities)

    no_found <- sapply(enriched_terms, function(ann){
        dim(ann)[1] == 0
    })
    enriched_terms <- enriched_terms[!no_found]

    enriched_terms <- .merge_annotations_full(enriched_terms, ontology = ontology)

    message(nrow(enriched_terms$enrichResults), " enriched terms found.")

    new("enrichData", enrichResults = enriched_terms$enrichResults,
        geneSets = enriched_terms$geneSets, enrichSources = ontology,
        enrichInfo = "clusterProfiler")
}


#'@importFrom clusterProfiler enricher
.annotate_custom <- function(cluster_communities, organismDB = "org.Hs.eg.db",
                                      universe, qvalueCutoff = 0.05, ontology = "Custom",
                                      pValueCutoff = 0.05, enrich_info,
                                      pAdjustMethod = "fdr", keyType, fun_id, ...){
    # if(!missing(keyType)){}
    if(missing(universe)){
        universe <- unlist(cluster_communities, use.names = FALSE)
    }
    enriched_terms <- lapply(seq_along(cluster_communities), function(cluster_unis_id){
        message(cluster_unis_id)
        cluster_unis <- cluster_communities[[cluster_unis_id]]
        do.call("enricher", list(gene = cluster_unis, universe = universe,
                                 pAdjustMethod = pAdjustMethod, pvalueCutoff = pValueCutoff,
                                 qvalueCutoff = qvalueCutoff, ... = ...))
    })

    names(enriched_terms) <- names(cluster_communities)

    no_found <- sapply(enriched_terms, function(ann){
        is.null(ann) || dim(ann)[1] == 0
    })

    enriched_terms <- enriched_terms[!no_found]
    enriched_terms <- .merge_annotations_full(enriched_terms, ontology = ontology)

    message(nrow(enriched_terms$enrichResults), "enriched terms found.")

    new("enrichData", enrichResults = enriched_terms$enrichResults,
        geneSets = enriched_terms$geneSets, enrichSources = "custom",
        enrichInfo = "custom")
}

#'@importFrom clusterProfiler merge_result
.merge_annotations_full <- function(cluster_annotation, ontology){
    merged_annotations <- merge_result(cluster_annotation)@compareClusterResult

    # Data frame renaming for standardization purposes
    if("ONTOLOGY" %in% names(merged_annotations)){
        names(merged_annotations)[colnames(merged_annotations) == "ONTOLOGY"] <- "termSource"
    } else{
        merged_annotations$termSource <- ontology
    }
    names(merged_annotations)[colnames(merged_annotations) == "query" | colnames(merged_annotations) == "Cluster"] <- "moduleID"
    names(merged_annotations)[colnames(merged_annotations) == "ID"] <- "termID"
    names(merged_annotations)[colnames(merged_annotations) == "Description"] <- "termDescription"


    # Transforms gene names into its corresponding protein identifiers
    if(length(cluster_annotation[[1]]@gene2Symbol)){
        uniprot_ids <- sapply(cluster_annotation, function(ann){
            gene_IDs <- strsplit(ann$geneID, split = "/")
            uni_IDs <- sapply(gene_IDs, function(ids){
                unis <- names(ann@gene2Symbol)[ann@gene2Symbol %in% ids]
                paste(unis, collapse = "/")
            })
        })
        merged_annotations$proteinIDs <- unlist(uniprot_ids, recursive = FALSE)
    } else{
        merged_annotations$proteinIDs <- merged_annotations$geneID
    }
    # Removes duplicate goID to proteinID dictionaries entries by creating a union dictionary
    gene_sets_union <- list()
    for(i in seq_along(cluster_annotation)){
        ann <- cluster_annotation[[i]]

        found <- !(names(ann@geneSets) %in% names(gene_sets_union))

        if(any(found)){
            gene_sets_union <- append(gene_sets_union, ann@geneSets[found])
        }
    }

    gene_sets_union <- gene_sets_union[names(gene_sets_union) %in% merged_annotations$termID]

    list(enrichResults = merged_annotations, geneSets = gene_sets_union)
}

#'@rdname annotate-clusters
#' @seealso \link{enrichPPIclusters} for the user-friendly implementation
#'@importFrom gprofiler2 gost gconvert
.annotate_gProfiler <- function(cluster_communities, organismDB = "hsapiens",
                                universe, pValueCutoff = 0.05, ontology = "GO:BP",
                                pAdjustMethod = "g_SCS", enrich_info = "gProfiler2", fun_id, ...){
    if(missing(universe)){
        cluster_communities_2_ensg <- lapply(cluster_communities,
                                            FUN = gconvert,
                                            organism = organismDB)
        universe_2_ensg <- do.call(rbind, cluster_communities_2_ensg)
    } else{
        cluster_communities_2_ensg <- lapply(cluster_communities,
                                            FUN = gconvert,
                                            organism = organismDB)
        universe_2_ensg <- gconvert(universe, organism = organismDB)
    }

    ontology <- toupper(ontology)
    ont_go <- ontology %in% c("BP", "CC", "MF")
    if(any(ont_go) & !any(grepl("GO:", x = ontology))){
        ontology[ont_go] <- paste0("GO:", ontology[ont_go])
    }
    gprofiler_results <- do.call("gost",list(
        query = lapply(cluster_communities_2_ensg, function(clu){clu$target}),
        user_threshold = pValueCutoff, organism = organismDB,
        correction_method = pAdjustMethod, custom_bg = universe_2_ensg$target,
        sources = ontology, evcodes = TRUE, ...))
    unique_go <- unique(gprofiler_results$result$term_id)

    go_2_ensg <- gconvert(unique_go, organism = "hsapiens", target = "ENSG")
    go_2_ensg <- go_2_ensg[,c("input", "target")]

    geneSets <- lapply(unique(go_2_ensg$input), function(go_id){
        ensg_from_go <- go_2_ensg$target[go_2_ensg$input == go_id]
        unique(universe_2_ensg$input[universe_2_ensg$target %in% ensg_from_go])
    })
    names(geneSets) <- unique(go_2_ensg$input)

    gprofiler_results <- gprofiler_results$result

    # Renaming columns for standardization purposes
    names(gprofiler_results)[colnames(gprofiler_results) == "source"] <- "termSource"
    names(gprofiler_results)[colnames(gprofiler_results) == "query"] <- "moduleID"
    names(gprofiler_results)[colnames(gprofiler_results) == "term_id"] <- "termID"
    names(gprofiler_results)[colnames(gprofiler_results) == "term_name"] <- "termDescription"
    # Finds the proteinIDs associated to an enriched GO and a module by
    # filtering those that are missing from the corresponding module
    gprofiler_results$proteinIDs <- vapply(seq_len(nrow(gprofiler_results)), function(go_module_id){

        gprof_dt <- gprofiler_results[go_module_id,]
        intersect_ensg_ids <- strsplit(gprof_dt$intersection, split = ",")[[1]]

        uni_go_dt <- cluster_communities_2_ensg[[gprof_dt$moduleID]]

        unis_go <- uni_go_dt$input[uni_go_dt$target %in% intersect_ensg_ids]
        paste(unique(unis_go), collapse = "/")
    }, FUN.VALUE = character(1))

    gprofiler_results$evcodes <- NULL
    gprofiler_results$intersection <- NULL

    message(nrow(gprofiler_results), " enriched terms found.")

    new("enrichData", enrichResults = gprofiler_results, geneSets = geneSets,
        universe = unlist(cluster_communities), enrichSources = ontology,
        enrichInfo = enrich_info)
}
