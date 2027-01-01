              #### Significance testing ####
#### Fold-change distribution in modules ####
#'@export
#'@title GO module analysis tests
#'@description Calculates significantly up and down-regulated modules and GO
#'  terms using a bootstrap test.
#'@inheritParams setPPIdb
#'@param groupVariable A string with the name of group variable available in
#'  featureData or a
#'@param contrasts A vector of linear contrasts similar to the ones given in the
#'  limma package. See examples
#'@param test Test to detect coordinated changes, either z.bootstrap or binomial
#'@param pValueThreshold p-value threshold for the statistical test
#'@param pAdjustMethod Type of p-value correction for GO term analysis tests.
#'@param minProteins Minimum length of module to perform the tests.
#'@param nrep Number of bootstrap samples to sample. Increases statistical
#'  p-value precision.
#'@param rand.seed Random seed to ensure reproducible results
#'@param fcCalcFun Function used to calculate log2 fold changes. One of linear
#'  model, manual, mean and none. Linear model uses a linear model to calculate
#'  fold-changes; manual calculates them directly by subtracting a subset of
#'  samples from another; mean calculates the mean between a subset of samples,
#'  useful when results are ratios between samples and none returns the data
#'  without applying any transformation, useful when the data is already in
#'  fold-change format.
#'@param isDataLog2 Boolean that indicates if the protein data is in log2 format
#'@param useGeometricMean Boolean that indicates if the user wants to calculate
#'  mean fold-changes with the geometric or aritmetic mean.
#'@param useAllProteins Boolean that indicates if all proteins from the
#'  experiment will be used for the bootstrap Z test random permutations.
#'@importFrom SummarizedExperiment colData assay
#'@importFrom stats model.matrix
modulePPIanalysis <- function(object, groupVariable, contrasts,
                              test = c("z.bootstrap", "binomial"),
                              pValueThreshold = 0.05, pAdjustMethod = "fdr",
                              nrep = 19999, minProteins = 3, rand.seed = 123,
                              fcCalcFun = c("linear model", "manual", "mean", "none"),
                              isDataLog2 = TRUE, useGeometricMean = TRUE,
                              useAllProteins = TRUE){
    test <- match.arg(test)
    test <- switch(test,
                    "z.bootstrap" = ".significance_test_z",
                    "binomial" = ".significance_test_binomial")
    if(fcCalcFun != "none"){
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
    }
    contrasts <- gsub(pattern = " ", replacement = "", contrasts)

    experimental_data <- assay(object@experimentalData)
    rownames(experimental_data) <-  rowData(object@experimentalData)$proteinIDs

    row_data <- rowData(object@experimentalData)

    if(!useAllProteins){
        keep <- rowData(object@experimentalData)$keep
        experimental_data <- experimental_data[keep,]
    }
    cluster_communities <- object@PPIdb@PPIcommunities
    enrich_results <- object@enrichData@enrichResults
    gene_sets <- object@enrichData@geneSets

    fcCalcFun <- match.arg(fcCalcFun)
    if(fcCalcFun == "none"){
        fc_fun_params <- list(row_data = row_data)
    } else{
        fc_fun_params<- list(geometric_mean = useGeometricMean,
                             log2_dt = isDataLog2, model_matrix = model_matrix)
    }
    fcCalcFun <- switch(fcCalcFun,
                        "linear model" = .fold_change_calc_lm,
                        "manual" = fold_change_calc,
                        "mean" = .mean_fun,
                        "none" = .none_fun)

    new_contrasts <- lapply(contrasts, .contrast_full_tests,
            experimental_data = experimental_data,
            cluster_communities = cluster_communities, gene_sets = gene_sets,
            enrich_results = enrich_results, test = test,
            pAdjustMethod = pAdjustMethod, nrep = nrep,
            minProteins = minProteins, rand.seed = rand.seed,
            fcCalcFun = fcCalcFun, fc_fun_params = fc_fun_params,
            pValueThreshold = pValueThreshold)
    object@contrastList <- c(object@contrastList, new_contrasts)
    validObject(object)
    object
}

.contrast_full_tests <- function(contrast, experimental_data, cluster_communities,
                            enrich_results, gene_sets, pValueThreshold, pAdjustMethod = "fdr",
                            minProteins = 3, nrep = 19999, rand.seed = 123, fcCalcFun,
                            test, fc_fun_params){
    # Calculating fold-changes
    contrast_fc <- do.call(fcCalcFun, c(list(data = experimental_data,
                                             contrs = contrast), fc_fun_params))
    contrast_fc_vec <- contrast_fc[[1]]
    names(contrast_fc_vec) <- rownames(contrast_fc)

    # Constructing the data matrices (module, term, module-term) that will be used for statistical testing
    unique_go_dt <- enrich_results[c("termSource", "termID", "termDescription")][!duplicated(enrich_results$termID),]
    unique_go_dt <- cbind(contrastName = contrast, testID = "FullTerm",
                          unique_go_dt, proteinIDs = vapply(
                              gene_sets[unique_go_dt$termID],
                              paste, collapse = "/",
                              FUN.VALUE = character(1)))
    module_go_dt <- enrich_results[c("moduleID", "termSource", "termID",
                                     "termDescription", "proteinIDs")]
    module_go_dt <- cbind(contrastName = contrast, testID = "ModuleTerm", module_go_dt)

    test_data <- list(
        moduleResults = data.frame(
            contrastName = contrast,
            testID = "Module",
            moduleID = names(cluster_communities),
            proteinIDs = vapply(cluster_communities, paste, collapse = "/",
                FUN.VALUE = character(1))),
        termResults = unique_go_dt,
        termModuleResults = module_go_dt
    )

    # Applying the statistical test to the matrices
    test_results <- lapply(test_data, .calculate_tests, full_ids_2_fc = contrast_fc_vec,
           test = test, pAdjustMethod = pAdjustMethod,
           minProteins = minProteins, nrep = nrep, rand.seed = rand.seed)
    message("Processed contrast: ", contrast)
    contrast_summary <- .contrast_results_summary(test_results,
                                            pValueThreshold = pValueThreshold)
    new("contrastResults", contrastName = contrast,
        foldChanges = contrast_fc_vec, contrastTests = test_results,
        contrastSummary = contrast_summary,
        contrastParams = c(pAdjustMetod = pAdjustMethod, test = test,
                           minProteins = minProteins, nrep = nrep,
                           rand.seed = rand.seed))
}

#'@importFrom stats p.adjust
.calculate_tests <- function(test_data, full_ids_2_fc, test,
                            pAdjustMethod = "fdr", minProteins = 3,
                            nrep = 19999, rand.seed = 123){
    results_colnames <- c("meanFC", "statistic", "p.value", "regulated")
    test_results <- apply(test_data, 1, .calculate_test,
                          full_ids_2_fc = full_ids_2_fc, test_fun = test,
                          nrep = nrep, rand.seed = rand.seed,
                          minProteins = minProteins)
    test_results <- do.call(rbind, test_results)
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
    data.frame(mean(as.numeric(test_fc), na.rm = TRUE),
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

#'@importFrom stats binom.test
.significance_test_binomial <- function(test_fc, full_fc, test_length,
                                        minProteins, nrep, rand.seed){
    test_fc <- test_fc[!is.na(test_fc)]
    full_fc <- full_fc[!is.na(full_fc)]
    test_fc <- unique(test_fc)

    if(length(test_fc) < minProteins){
        return(list(statistic = NA, p.value = NA, regulated = NA))
    }
    p <- full_fc >= 0
    p <- sum(p)/length(p)

    pos_fc <- ifelse(test_fc >= 0, TRUE, FALSE)
    binomial_direction <- ifelse(sum(pos_fc) >= sum(!pos_fc), "Up", "Down")
    binom_results <- binom.test(x = sum(pos_fc), alternative = "two.sided", n = test_length, p = p)
    return(list(statistic = binom_results$statistic,
                p.value = binom_results$p.value,
                regulated = binomial_direction))
}

#'@importFrom stats sd
.significance_statistic <- function(values){
    mean(values)/sd(values)
}

#'@importFrom limma makeContrasts
fold_change_calc <- function(data, model_matrix, contrs, geometric_mean = TRUE,
                            log2_dt = TRUE){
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

#'@importFrom limma makeContrasts lmFit contrasts.fit
.fold_change_calc_lm <- function(data, model_matrix, contrs, log2_dt = TRUE,
                                geometric_mean = TRUE){
    if(log2_dt & !geometric_mean){
        data <- 2^data
    } else if(!log2_dt & geometric_mean){
        data <- log2(data)
    }
    contrast_matrix <- makeContrasts(levels = model_matrix, contrasts = contrs)
    data_fit <- lmFit(data, design = model_matrix)
    data_fit <- contrasts.fit(data_fit, contrasts = contrast_matrix)
    as.data.frame(data_fit$coefficients)
}

.none_fun <- function(data, row_data, contrs){
    if(all(colnames(data) %in% contrs)){
        return(data[contrs])
    } else if(any(colnames(row_data) %in% contrs)){
        return(row_data[contrs])
    } else{
        stop("Contrast must match data column names")
    }
}

.mean_fun <- function(data, model_matrix, contrs, log2_dt, geometric_mean){
    if(log2_dt & !geometric_mean){
        data <- 2^data
    } else if(!log2_dt & geometric_mean){
        data <- log2(data)
    }
    if(!any(colnames(model_matrix) == contrs)){stop("Contrasts must match a group variable name")}
    sample_ids <- model_matrix[,colnames(model_matrix) == contrs] == 1
    mean_res <- as.data.frame(apply(data[sample_ids], 1, mean))
    colnames(mean_res) <- contrs
    mean_res
}
