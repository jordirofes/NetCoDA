#### Significance testing ####
#### Fold-change distribution in modules ####
#'@export
#'@title GO module analysis tests
#'@description Calculates significantly up and down-regulated modules and GO terms using a bootstrap test.
#'@inheritParams setPPIdb
#'@param groupVariable A string with the name of group variable available in featureData or a
#'@param contrasts A vector of linear contrasts similar to the ones given in the limma package. See examples
#'@param test Test to detect coordinates changes either z.bootstrap or binomial
#'@param pAdjustMethod Type of p-value correction for GO term analysis tests.
#'@param minProteins Minimum length of module to perform the tests.
#'@param nrep Number of bootstrap samples to sample.
#'@param rand.seed Random seed to ensure reproducible results
#'@importFrom SummarizedExperiment colData assay
modulePPIanalysis <- function(object, groupVariable, contrasts,
                              test = c("z.bootstrap", "binomial"), pAdjustMethod = "fdr",
                              nrep = 19999, minProteins = 3, rand.seed = 123,
                              isDataLog2 = TRUE, useGeometricMean = TRUE,
                              useAllProteins = TRUE){
    test <- match.arg(test)
    test <- switch(test,
                    "z.bootstrap" = ".significance_test_z",
                    "binomial" = ".significance_test_binomial")

    if(length(groupVariable) == 1 && (is.numeric(groupVariable) || is.character(groupVariable) &&
                                      groupVariable %in% colnames(colData(object@experimentalData)))){
        pheno_data <- colData(object@experimentalData)
        pheno_data[[groupVariable]] <- as.factor(pheno_data[[groupVariable]])
        group_variable <- pheno_data[[groupVariable]]
    } else if(length(groupVariable) == ncol(object@experimentalData) && is.character(groupVariable)){
        group_variable <- as.factor(groupVariable)
        colData(object@experimentalData)$groupVariable <- group_variable
    } else{stop("groupVariable must be a character/numeric indicating the",
                "group column in the feature data or a character with the each sample group.")}

    model_matrix <- model.matrix(~ group_variable + 0)
    colnames(model_matrix) <- levels(group_variable)

    contrasts <- gsub(pattern = " ", replacement = "", contrasts)

    experimental_data <- assay(object@experimentalData)
    rownames(experimental_data) <-  rowData(object@experimentalData)$proteinIDs

    if(!useAllProteins){
        keep <- rowData(object@experimentalData)$keep
        experimental_data <- experimental_data[keep,]

    }
    cluster_communities <- object@PPIdb@PPIcommunities
    enrich_results <- object@enrichData@enrichResults
    gene_sets <- object@enrichData@geneSets

    new_contrasts <- lapply(contrasts, .contrast_full_tests,
            experimental_data = experimental_data,
            cluster_communities = cluster_communities, gene_sets = gene_sets,
            enrich_results = enrich_results, test = test,
            pAdjustMethod = pAdjustMethod, nrep = nrep,
            minProteins = minProteins, rand.seed = rand.seed,
            useGeometricMean = useGeometricMean, isDataLog2 = isDataLog2,
            model_matrix = model_matrix)
    object@contrastList <- c(object@contrastList, new_contrasts)
    validObject(object)
    object
}

.contrast_full_tests <- function(contrast, experimental_data, cluster_communities,
                            enrich_results, gene_sets, pAdjustMethod = "fdr",
                            minProteins = 3, nrep = 19999, rand.seed = 123,
                            test, isDataLog2, useGeometricMean, model_matrix){
    contrast_fc <- fold_change_calc(
        experimental_data, model_matrix = model_matrix,
        contrs = contrast, log2_dt = isDataLog2,
        geometric_mean = useGeometricMean)
    contrast_fc_vec <- contrast_fc[[1]]
    names(contrast_fc_vec) <- rownames(contrast_fc)
    unique_go_dt <- enrich_results[c("termSource", "termID", "termDescription")][!duplicated(enrich_results$termID),]
    unique_go_dt <- cbind(contrastName = contrast, testID = "FullTerm",
                          unique_go_dt, proteinIDs = vapply(
                              gene_sets[unique_go_dt$termID],
                              paste, collapse = "/",
                              FUN.VALUE = character(1)))
    module_go_dt <- enrich_results[c("termSource", "termID",
                                     "termDescription", "proteinIDs")]
    module_go_dt <- cbind(contrastName = contrast, testID = "ModuleTerm", module_go_dt)

    test_data <- list(
        moduleResults = data.frame(
            contrastName = contrast,
            testID = "Module",
            moduleID = names(cluster_communities),
            proteinIDs = vapply(cluster_communities, paste, collapse = "/",
                FUN.VALUE = character(1))),
        goResults = unique_go_dt,
        goModuleResults = module_go_dt
    )
    test_results <- lapply(test_data, .calculate_tests, full_ids_2_fc = contrast_fc_vec,
           test = test, pAdjustMethod = pAdjustMethod,
           minProteins = minProteins, nrep = nrep, rand.seed = rand.seed)
    new("contrastResults", contrastName = contrast,
        foldChanges = contrast_fc_vec, contrastTests = test_results,
        contrastParams = c(pAdjustMetod = pAdjustMethod, test = test,
                           minProteins = minProteins, nrep = nrep,
                           rand.seed = rand.seed))
}

.calculate_tests <- function(test_data, full_ids_2_fc, test,
                            pAdjustMethod = "fdr", minProteins = 3,
                            nrep = 19999, rand.seed = 123){
    browser()
    results_colnames <- c("meanFC", "statistic", "p.value", "regulated")
    test_results <- apply(test_data, 1, .calculate_test,
                          full_ids_2_fc = full_ids_2_fc, test_fun = test,
                          nrep = nrep, rand.seed = rand.seed,
                          minProteins = minProteins)
    test_results <- as.data.frame(do.call(rbind, test_results))
    colnames(test_results) <- results_colnames
    test_results$adj.p.value <- p.adjust(test_results$p.value, method = pAdjustMethod)
    cbind(test_data[!colnames(test_data) %in% "proteinIDs"],
          test_results, test_data["proteinIDs"])
}

.calculate_test <-  function(unit_2_test, full_ids_2_fc, nrep,
                             rand.seed, minProteins, test_fun){
    test_ids <- unlist(strsplit(unit_2_test[["proteinIDs"]], split = "/"))
    test_fc <- full_ids_2_fc[test_ids]

    test_results <- do.call(test_fun,
                            args = list(test_fc = test_fc,
                                        full_fc = full_ids_2_fc,
                                        test_length = length(test_fc),
                                        nrep = nrep, rand.seed = rand.seed,
                                        minProteins = minProteins))
    list(mean(as.numeric(test_fc), na.rm = TRUE),
        unname(test_results[["statistic"]]),
        test_results[["p.value"]],
        test_results[["regulated"]])
}

#'@importFrom matrixStats colSds
.significance_test_z <- function(test_fc, full_fc, test_length,
                                minProteins, nrep, rand.seed){
    test_fc <- test_fc[!is.na(test_fc)]
    full_fc <- full_fc[!is.na(full_fc)]

    test_fc <- unique(test_fc)

    test_length <- length(test_fc)

    if(length(test_fc) < minProteins | length(unique(test_fc)) < minProteins){
        return(list(statistic = NA, p.value = NA, regulated = NA))
    }
    observed_statistic <- .significance_statistic(values = test_fc)

    set.seed(rand.seed)
    # random_statistics <- sapply(seq_len(nrep), function(rand_rep){
    #     random_fc <- sample(full_fc, size = test_length, replace = FALSE)
    #     significance_statistic(values = random_fc)
    # })
    random_data <- matrix(sample(full_fc, size = test_length*nrep, replace = TRUE),
                          nrow = test_length, ncol = nrep)

    random_statistics <- colMeans(random_data)/colSds(random_data)

    positive_stat <- observed_statistic > random_statistics
    module_perc <- (sum(positive_stat) + 1)/(nrep + 1)
    module_perc2 <- (sum(!positive_stat) + 1)/(nrep + 1)
    #module_pvalue <- min(p_vals <- c(module_perc, 1 - module_perc)) * 2
    module_pvalue <- min(p_vals <- c(module_perc, module_perc2)) * 2

    list(statistic = observed_statistic, p.value = module_pvalue,
         regulated = ifelse(which.min(p_vals) == 1, "Down", "Up"))
}

.significance_test_binomial <- function(test_fc = test_fc,
                            full_fc = full_fc, test_length = test_length,
                            minProteins = minProteins, nrep = nrep,
                            rand.seed = rand.seed){
    test_fc <- test_fc[!is.na(test_fc)]
    full_fc <- full_fc[!is.na(full_fc)]
    test_fc <- unique(test_fc)

    if(length(test_fc) < minProteins){
        return(list(statistic = NA, p.value = NA, regulated = NA))
    }

    pos_fc <- ifelse(test_fc >= 0, TRUE, FALSE)
    binomial_direction <- ifelse(sum(pos_fc) >= sum(!pos_fc), "Up", "Down")
    binom_results <- binom.test(x = sum(pos_fc), alternative = "two.sided", n = test_length, p = 0.5)
    return(list(statistic = binom_results$statistic,
                p.value = binom_results$p.value,
                regulated = binomial_direction))
}

.significance_statistic <- function(values){
    mean(values)/sd(values)
}

#'@importFrom limma makeContrasts
fold_change_calc <- function(data, model_matrix, contrs, geometric_mean = FALSE, log2_dt = FALSE){
    if(log2_dt & !geometric_mean){
        data <- 2^data
    } else if(!log2_dt & geometric_mean){
        data <- log2(data)
    }
    # Create contrasts vectors
    contrast_matrix <- makeContrasts(levels = model_matrix,contrasts = contrs)
    sample_contrast <- model_matrix %*% contrast_matrix
    # For each contrast we calculate the corresponding log2 fold-changes
    fold_changes <- apply(sample_contrast, 2, function(contrast){
        # Samples
        sample_pos <- as.vector(contrast > 0)
        sample_neg <- as.vector(contrast < 0)
        if(geometric_mean){
            fold_change <- apply(data, 1, function(protein){
                mean(as.numeric(protein[sample_pos]), na.rm = TRUE) - mean(as.numeric(protein[sample_neg]), na.rm = TRUE)
            })
        } else{
            fold_change <- apply(data, 1, function(protein){
                log2(mean(as.numeric(protein[sample_pos]), na.rm = TRUE)/mean(as.numeric(protein[sample_neg]), na.rm = TRUE))
            })
        }

        return(fold_change)
    })
    fold_changes <- as.data.frame(fold_changes)
    # fold_changes$proteins <- rownames(data)
    fold_changes
}
