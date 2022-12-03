#'@name annotate_clusters
#'@title Functions for PPI cluster enrichment analysis
#'@inheritParams setPPIdb
#'@param organismDB Organism database to use for annotation. For gProfiler see
#'  \code{\link{gost}} and for clusterProfiler see \code{\link{AnnotationDb-objects}}.
#'@param universe Background list of identifiers to perform the
#'  overrepresentation test. By default uses all network matched proteins
#'@param pValueCutoff p-value cutoff.
#'@param ont Ontology to perform the enrichment. Usually one of BP, CC or MF. Go
#'  to the See Also for more available options.
#'@param pAdjustMethod Method to correct for multiple testing. Go to the See
#'  Also section for more available correction methods.
#'@param ... Other params available in enrichGO or gost.
#'@seealso For ontology sources, pAdjustMethods: for gProfiler see
#'  \code{\link{gost}} and for clusterProfiler see \code{\link{enrichGO}}.
#'@export
enrichPPIclusters <- function(object, enrichFun = "gProfiler2",
                        organismDB = "hsapiens",
                        ont = if(enrichFun == "gProfiler2").gProfiler_sources else .clusterProfiler_sources,
                        pAdjustMethod = if(enrichFun == "gProfiler2") .gProfiler_pvalue_methods else p.adjust.methods,
                        pValueCutoff = 0.05, universe, ...){
    enrichFun <- match.arg(enrichFun, choices = c("gProfiler2", "clusterProfiler"))
    pAdjustMethod <- match.arg(pAdjustMethod)

    # allow_multiple <- switch(enrichFun,
    #                          "clusterProfiler" = FALSE,
    #                          "gProfiler2" = TRUE)
    ont <- match.arg(ont)

    if(enrichFun == "clusterProfiler"){
        if(!is(organismDB, "OrgDB")){
            if(!require(organismDB) | !grepl(pattern = ".db$", organismDB)){
                stop("Given organism database is not installed or incorrect")
            }
        }
    }
    enrichFun <- switch(enrichFun,
                    "gProfiler2" = ".annotate_gProfiler",
                    "clusterProfiler" = ".annotate_clusterProfiler",
                    stop("Unrecognized enrichment function. Must be gProfiler2 or clusterProfiler"))

    cluster_communities <- object@PPIdb@PPIcommunities
    if(missing(universe)){universe <- unlist(cluster_communities)}
    object@enrichData <- do.call(enrichFun,
        args = list(cluster_communities = cluster_communities,
                    organismDB = organismDB,
                    ont = ont,
                    pAdjustMethod = pAdjustMethod,
                    pValueCutoff = pValueCutoff,
                    ...))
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
.annotate_clusterProfiler <- function(cluster_communities, organismDB = "org.Hs.eg.db",
                                    universe, qvalueCutoff = 0.05,
                                    pvalueCutoff = 0.05, ont = "BP",
                                    pAdjustMethod = "fdr",
                                    keyType = "UNIPROT", ...){
    if(missing(universe)){
        universe <- unlist(cluster_communities)
    }

    enriched_terms <- lapply(seq_along(cluster_communities), function(cluster_unis_id){
        message(cluster_unis_id)
        cluster_unis <- cluster_communities[[cluster_unis_id]]
        do.call("enrichGO", list(gene = cluster_unis, universe = universe,
                                OrgDb = organismDB, ont = ont,
                                pAdjustMethod = pAdjustMethod, readable = TRUE,
                                pvalueCutoff = pvalueCutoff, keyType = keyType,
                                qvalueCutoff = qvalueCutoff, ... = ...))
    })

    names(enriched_terms) <- names(cluster_communities)

    no_found <- sapply(enriched_terms, function(ann){
        dim(ann)[1] == 0
    })

    enriched_terms <- enriched_terms[!no_found]
    enriched_terms <- .merge_annotations_full(enriched_terms, ont = ont)

    message(nrow(merged_results$results), "enriched terms found.")

    new("enrichData", enrichResults = enriched_terms$enrichResults,
        geneSets = enriched_terms$geneSets, enrichInfo = "clusterProfiler")
}

#'@importFrom clusterProfiler merge_result
.merge_annotations_full <- function(cluster_annotation, ont){
    merged_annotations <- merge_result(cluster_annotation)@compareClusterResult

    # Data frame renaming for standardization purposes
    if("ONTOLOGY" %in% names(merged_annotations)){
        names(merged_annotations)[colnames(merged_annotations) == "ONTOLOGY"] <- "termSource"
    } else{
        merged_annotations$termSource <- ont
    }
    names(merged_annotations)[colnames(merged_annotations) == "query"] <- "clusterID"
    names(merged_annotations)[colnames(merged_annotations) == "ID"] <- "termID"
    names(merged_annotations)[colnames(merged_annotations) == "Description"] <- "termDescription"


    # Transforms gene names into its corresponding protein identifiers
    uniprot_ids <- sapply(cluster_annotation, function(ann){
        gene_IDs <- strsplit(ann$geneID, split = "/")
        uni_IDs <- sapply(gene_IDs, function(ids){
            unis <- names(ann@gene2Symbol)[ann@gene2Symbol %in% ids]
            paste(unis, collapse = "/")
        })
    })
    merged_annotations$proteinIDs <- unlist(uniprot_ids, recursive = FALSE)

    # Removes duplicate goID to proteinID dictionaries entries by creating a union dictionary
    gene_sets_union <- list()
    for(i in seq_along(cluster_annotation)){
        ann <- cluster_annotation[[i]]

        found <- !(names(ann@geneSets) %in% names(gene_sets_union))

        if(any(found)){
            gene_sets_union <- append(gene_sets_union, ann@geneSets[found])
        }
    }
    list(enrichResults = merged_annotations, geneSets = gene_sets_union)
}

#'@rdname annotate-clusters
#' @seealso \link{enrichPPIclusters} for the user-friendly implementation
#'@importFrom gprofiler2 gost gconvert
.annotate_gProfiler <- function(cluster_communities, organismDB = "hsapiens",
                                universe, pValueCutoff = 0.05, ont = "GO:BP",
                                pAdjustMethod = "g_SCS", ...){
    if(missing(universe)){
        universe <- unlist(cluster_communities)
    }
    ont <- toupper(ont)
    ont_go <- ont %in% c("BP", "CC", "MF")
    if(any(ont_go) & !any(grepl("GO:", x = ont))){
        ont[ont_go] <- paste0("GO:", ont[ont_go])
    }
    gprofiler_results <- do.call("gost",list(cluster_communities,
                            user_threshold = pValueCutoff,
                            organism = organismDB,
                            correction_method = pAdjustMethod,
                            custom_bg = universe, sources = ont, ... = ...))

    unique_go <- unique(gprofiler_results$result$term_id)
    # We search which protein identifiers are associated to each enriched GO in the universe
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

    gprofiler_results <- gprofiler_results$result

    # Renaming columns for standardization purposes
    names(gprofiler_results)[colnames(gprofiler_results) == "source"] <- "termSource"
    names(gprofiler_results)[colnames(gprofiler_results) == "query"] <- "clusterID"
    names(gprofiler_results)[colnames(gprofiler_results) == "term_id"] <- "termID"
    names(gprofiler_results)[colnames(gprofiler_results) == "term_name"] <- "termDescription"
    # Finds the proteinIDs associated to an enriched GO and a module by
    # filtering those that are missing from the corresponding module

    gprofiler_results$proteinIDs <- vapply(seq_len(nrow(gprofiler_results)), function(go_module_id){
        unis_go <- geneSets[[gprofiler_results$termID[go_module_id]]]
        unis_go <- unis_go[unis_go %in% cluster_communities[[gprofiler_results$clusterID[go_module_id]]]]
        paste(unis_go, collapse = "/")
    }, FUN.VALUE = character(1))

    message(nrow(gprofiler_results), " enriched terms found.")

    new("enrichData", enrichResults = gprofiler_results,
         geneSets = geneSets, universe = universe, enrichInfo = paste0("gProfiler2"))
}
