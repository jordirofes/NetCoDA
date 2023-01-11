#### Master Function ####

#'@export
#'@title Mean absolute fold-change difference against distance plot
#'
#'@description Calculates the absolute mean fold-change difference of all proteins at different
#'distances in a protein-protein interaction network and plots it for each given
#'contrast. It performs random permutations of nodes and plots the expected random
#'absolute mean fold-change difference and optionally can plot the whole distribution of
#'differences.
#'@param data_fc Data frame with fold-changes for each contrast and with uniprot identifiers.
#'@param data_names Integer
#'@param prot_graph An Igraph graph with the protein-protein interactions, with vertex as the uniprot identifiers.
#'@param max_dist The maximum distance to be plotted.
#'@param random A boolean that indicates to plot the expected random absolute
#'mean fold-change
#'@param ntries The number of random permutations to be calculated if random
#'equals TRUE
#'@param distribution A boolean that indicates if the whole absolute mean fold-change
#'differences have to be plot
#'@param violin A boolean that indicates if the distribution are to be plot as violin or boxplot.
#'@param return_dt A boolean that indicates if the plot data will be return.
#'@param palette A boolean that indicates if a RColorBrewer palette will be used.
#'@param distance_score The score to be used in the distance calculations, one of fold change or correlation
#'@param fc_calc_fun The fold-change calculation function
#'@param ... Other parameters available in fold_change_calc
#'@returns A ggplot with the absolute mean fold-change difference at each distance
#'of the PPI and optionally the data used to plot it

calc_fc_distance_plot <- function(object, groupVariable, contrasts, max_dist = 7, random = TRUE,
                                  ntries = 50, distribution = FALSE, violin = FALSE,
                                  return_dt = FALSE, palette = FALSE, palette_name = "Dark2",
                                  distance_score = c("fold change", "correlation"),
                                  fc_calc_fun = c("linear model", "manual", "mean", "none"),
                                  geometric_mean = TRUE, log2_dt = TRUE){

    distance_score <- match.arg(distance_score)

    prot_graph <- PPIgraph(object)
    prot_dt <- assay(experimentalData(object))

    if(distance_score == "fold change"){

        fc_calc_fun <- match.arg(fc_calc_fun)

        contrasts <- gsub(pattern = " ", replacement = "", contrasts)

        if(fc_calc_fun == "none"){
            fc_calc_fun_params <- list(data = prot_dt, contrs = contrasts)
        } else{
            group_variable <- as.factor(colData(experimentalData(object))[[groupVariable]])

            model_matrix <- model.matrix(~ group_variable + 0)
            colnames(model_matrix) <- levels(group_variable)

            fc_calc_fun_params <- list(data = prot_dt, model_matrix = model_matrix,
                                       contrs = contrasts, log2_dt = log2_dt,
                                       geometric_mean = geometric_mean)
        }

        fc_calc_fun <- switch(fc_calc_fun,
                              "linear model" = .fold_change_calc_lm,
                              "manual" = fold_change_calc,
                              "mean" = .mean_fun,
                              "none" = .none_fun)


        data_fc <- do.call(fc_calc_fun,
                           args = fc_calc_fun_params)
    } else if(distance_score == "correlation"){
        if(missing(groupVariable)){
            data_fc <- prot_dt
        } else{
            group_variable <- as.factor(colData(experimentalData(object))[[groupVariable]])
            data_fc <- prot_dt[group_variable %in% contrasts]
        }
    }

    # Calculates all distances
    distMatrix <- distances(prot_graph, v=V(prot_graph), to=V(prot_graph))
    distMatrix[upper.tri(distMatrix)] <- Inf
    mat_dist <- unique(as.vector(distMatrix))
    mat_dist <- mat_dist[!is.infinite(mat_dist)]
    mat_dist <- max(mat_dist)
    if(mat_dist < max_dist){
        max_dist <- mat_dist
    }
    data_names <- rownames(data_fc)

    # We subset the data with the proteins found in the network
    data_fc <- subset(data_fc, data_names %in% rownames(distMatrix))

    data_names <- data_names[data_names %in% rownames(distMatrix)]

    mean_fc_dt <- .calculate_fc_distance(data_fc = data_fc, data_names = data_names,
                                         distMatrix = distMatrix, max_dist = max_dist, ntries = ntries,
                                         random = random, full_dt = distribution, distance_score = distance_score)

    mean_fc_dist_plot <- .fc_distance_plot(mean_fc_dt = mean_fc_dt, max_dist = max_dist,
                                           random = random, distribution = distribution,
                                           violin = violin, palette = palette,
                                           palette_name = palette_name)
    if(return_dt){
        return(list(mean_fc_dt, mean_fc_dist_plot))
    }
    return(mean_fc_dist_plot)
}

.calculate_fc_distance <- function(data_fc, data_names, distMatrix, max_dist,
                                   ntries, random, full_dt, distance_score){
    found_prots <- rownames(distMatrix) %in% data_names
    distMatrix <- distMatrix[found_prots, found_prots]
    # Data fold-change re-order so that it matches with the matrix rownames
    data_fc <- lapply(rownames(distMatrix), function(x){data_fc[data_names == x,]})
    data_fc <- as.data.frame(do.call(rbind, data_fc))

    switch(distance_score,
           "fold change" = {
               ctrs_names <- colnames(data_fc)
               ### Iterates along each group comparison
               fc_mean_dist <- lapply(seq_along(data_fc), function(comp){
                   ctrs_name <- ctrs_names[comp]
                   ctrs_dt <- data_fc[,comp]

                   dt <- .fc_diff_mat_calc(fc_vec = ctrs_dt)

                   ### Calculates the observed fold change distribution or statistics
                   std_dist <- .calc_observed_fc_dist(dt = dt, distMatrix = distMatrix,
                                                      max_dist = max_dist, full_dt = full_dt,
                                                      class = ctrs_name, type = "Experimental",
                                                      rep_id = ctrs_name)
                   ### For each repetition searches the fold changes for each distance
                   if(random){
                       fc_dt <- .calc_random_fc_dist(dt = dt, distMatrix = distMatrix,
                                                     class = ctrs_name, full_dt = full_dt,
                                                     ntries = ntries, max_dist = max_dist)
                       std_dist <- rbind(fc_dt, std_dist)
                   }
                   std_dist
               })
               return(do.call(rbind, fc_mean_dist))
           },
           "correlation" = {
               dt <- cor(t(data_fc))
               std_dist <- .calc_observed_fc_dist(dt = dt, distMatrix = distMatrix,
                                                  max_dist = max_dist, full_dt = full_dt,
                                                  class = "Correlation", type = "Experimental",
                                                  rep_id = "correlation")
               ### For each repetition searches the fold changes for each distance
               if(random){
                   fc_dt <- .calc_random_fc_dist(dt = dt, distMatrix = distMatrix,
                                                 class = "Correlation", full_dt = full_dt,
                                                 ntries = ntries, max_dist = max_dist)
                   std_dist <- rbind(fc_dt, std_dist)

               }
               std_dist
           }
    )
}

#### FC distance PLOT ####

.fc_diff_mat_calc <- function(fc_vec){
    fc_diff <- matrix(nrow = length(fc_vec), ncol = length(fc_vec))
    for(i in seq_len(nrow(fc_diff))){
        for(j in seq_len(nrow(fc_diff))){
            # if(j > i){next}
            if(j == i){fc_diff[i, j] <- 0}
            fc_diff[i, j] <- fc_vec[i] - fc_vec[j]
        }
    }
    return(fc_diff)
}

.calc_observed_fc_dist <- function(dt, distMatrix, max_dist, full_dt, class, type = "Experimental", rep_id){
    std_dist <- lapply(1:max_dist, function(distance){
        dt_dist <- as.numeric(as.vector(dt[distMatrix == distance]))
        #dt_dist <- unique(dt_dist[!is.na(dt_dist)])
        dt_dist <- dt_dist[!is.na(dt_dist)]
        # We eliminate 0 and 1, counting they are duplicated fold-changes or correlations
        if(class == "correlation"){
            dt_dist <- dt_dist[!(dt_dist == 1)]
        } else{
            dt_dist <- dt_dist[!(dt_dist == 0)]
        }

        if(full_dt){
            return(data.frame("FCdiff" = dt_dist,
                              "Class" = class,
                              "Type" = paste(class, type),
                              "Class_Type" = paste(class, type),
                              "Distance" = distance,
                              "Id" = paste0(type, class)))
        } else{
            return(data.frame("MeanAbsFCdifference" = mean(abs(dt_dist)),
                              "StandardError" = sd(dt_dist)/sqrt(length(dt_dist)),
                              "Class" = class,
                              "Type" = type,
                              "Class_Type" = paste(class, type),
                              "Distance" = distance,
                              "Id" = paste0(type, "_", rep_id)))
        }
    })
    std_dist <- do.call(rbind, std_dist)
    return(std_dist)
}

.calc_random_fc_dist <- function(dt, distMatrix, class, full_dt, max_dist, ntries){

    rep_idx <- replicate(n = ntries, expr = {
                sample(x = 1:nrow(distMatrix),
                    size = nrow(dt), replace = FALSE)
    })
    # fc_dt <- bplapply(seq_len(ncol(rep_idx)), FUN = mean_fc_for_each_random_iteration, fc_pos_list = fc_pos_list,
    #                   full_dt = full_dt,  max_dist = max_dist,  rep_idx = rep_idx, dt = dt, class = class)
    fc_dt <- lapply(seq_len(ncol(rep_idx)), function(rep_id){
        message(rep_id)
        rand_seq <- rep_idx[,rep_id]
        .calc_observed_fc_dist(dt = dt, distMatrix = distMatrix[rand_seq, rand_seq],
                              max_dist = max_dist, full_dt = full_dt,
                              class = class, type = "Random", rep_id = rep_id)
    })
    do.call(rbind, fc_dt)
}


#'@importFrom ggplot2 ggplot xlab ylab geom_violin geom_boxplot theme_minimal geom_errorbar geom_point geom_line facet_grid scale_color_manual
.fc_distance_plot <- function(mean_fc_dt, color = "Class", group = "Type", max_dist = 20, random,
                             distribution = FALSE, violin = TRUE, palette = FALSE, palette_name = "Dark2"){
    plot_data <- subset(mean_fc_dt, as.numeric(Distance) <= max_dist)
    if(palette){
        if(length(unique(mean_fc_dt[[color]])) > brewer.pal.info$maxcolors[rownames(brewer.pal.info) == palette_name]){
            warning("Not enough palette colors, using the defaults")
            palette <- FALSE
        }
    }

    if(palette){
        col_palette <- RColorBrewer::brewer.pal(n = length(unique(mean_fc_dt[color])), name = palette_name)

        col_ids <- sample(seq_along(col_palette), size = length(unique(plot_data$Class)), replace = FALSE)
        col_palette <- col_palette[col_ids]

        if(random){
            col_palette_2 <- sapply(col_palette, FUN = function(x){
                col_fun <- colorRampPalette(colors = c(x, "white"))
                return(col_fun(4)[3])
            })
            col_paste <- paste(col_palette, col_palette_2)
            col_palette <- unlist(strsplit(col_paste, split = " "))
            color <- "Class_Type"
        }
    } else{
        if(random){
            color  <- "Class_Type"
        }
    }

    if(random){
        plot_data_rd <- subset(plot_data, Type == "Random")
        plot_data <- subset(plot_data, Type != "Random")

        plot_data_rd_mean <- lapply(unique(plot_data_rd$Class), function(rand_dt_id){
            rand_dt <- plot_data_rd[plot_data_rd$Class == rand_dt_id,]

            rand_dt_mean <- data.frame("MeanAbsFCdifference" = tapply(rand_dt$MeanAbsFCdifference,
                                                                        INDEX = rand_dt$Distance, FUN = mean),
                                        "LowerQuantile" = tapply(rand_dt$MeanAbsFCdifference,
                                                                        INDEX = rand_dt$Distance,
                                                                        FUN = quantile, probs = 0.05),
                                        "UpperQuantile" = tapply(rand_dt$MeanAbsFCdifference,
                                                                        INDEX = rand_dt$Distance,
                                                                        FUN = quantile, probs = 0.95))
            rand_dt_mean$Distance <- as.numeric(rownames(rand_dt_mean))
            rand_dt_mean$Type <- unique(rand_dt$Type)
            rand_dt_mean$Class_Type <- unique(rand_dt$Class_Type)
            rand_dt_mean$Class <- unique(rand_dt$Class)
            rand_dt_mean
        })
        plot_data_rd_mean <- do.call(rbind, plot_data_rd_mean)
    }

    if(distribution){
        plot <- ggplot(data = plot_data, aes(x = as.factor(Distance),
                                         y = as.numeric(abs(FCdiff)),
                                         color = .data[[color]], group = .data[[group]])) + theme_minimal() + ylab("Distance") +
            xlab("Mean Absolute Fold Change difference")
        if(violin){
            plot <- plot + geom_violin()
        } else{
            plot <- plot + geom_boxplot()
        }
    } else{
        plot <- ggplot(data = plot_data, aes(x = as.factor(Distance),
                                             y = as.numeric(MeanAbsFCdifference),
                                             color = .data[[color]], group = .data[[group]])) + theme_minimal() +
            xlab("Distance") + ylab("Mean Absolute Score") +
            geom_errorbar(aes(ymin = as.numeric(MeanAbsFCdifference) - as.numeric(StandardError),
                        ymax = as.numeric(MeanAbsFCdifference) + as.numeric(StandardError)), width=.1) +
            geom_point() + geom_line(key_glyph = "rect")
    }
    if(palette){
        plot <- plot + scale_colour_manual(values = col_palette)
    }
    if(random){
        plot <- plot + geom_point(data = plot_data_rd_mean, aes(x = as.factor(Distance),
                                                                 y = as.numeric(MeanAbsFCdifference),
                                                                 color = .data[[color]], group = .data[[group]])) +
            geom_line(data = plot_data_rd_mean, aes(x = as.factor(Distance),
                                                    y = as.numeric(MeanAbsFCdifference),
                                                    color = .data[[color]], group = .data[[group]]), key_glyph = "rect") +
            geom_ribbon(data = plot_data_rd_mean, aes(xmin = Distance, xmax = Distance, ymin = LowerQuantile,
                                                        ymax = UpperQuantile, alpha = 0.005, fill = .data[[color]]),
                        show.legend = FALSE, colour = NA) +
            facet_grid(cols = vars(.data[["Class"]])) + theme(legend.title = element_blank())
        if(palette){
            plot <- plot + scale_fill_manual(values = unname(col_palette_2))
        }
    }
    return(plot)
}



#'@export
cluster_score <- function(object, score_fun = "mean distance", nrep = 5000){
    ppi_graph <- PPIgraph(object)
    ppi_communities <- PPIcommunities(object)
    if(!is.function(score_fun)){
        score_fun <- match.arg(score_fun)
        score_fun <- switch(score_fun, "mean distance" = .mean_distance_score,
               stop("Invalid score_fun"))
    }

    observed_score <- score_fun(ppi_graph, ppi_communities, res_type = "Experimental")

    graph_nodes <- get.vertex.attribute(ppi_graph, name = "name")

    rand_reps <- replicate(n = nrep,
                        expr = {
                            sample(x = graph_nodes, size = length(graph_nodes),
                                replace = FALSE)
                        }, simplify = "array")

    random_score <- lapply(seq_len(ncol(rand_reps)), function(rand_rep_id){
        perm_graph <- set.vertex.attribute(ppi_graph, name = "name",
                                           value = rand_reps[,rand_rep_id])
        score_fun(perm_graph, ppi_communities, res_type = "Random")
    })
    random_score <- do.call(rbind, random_score)

    ggplot() + geom_point(data = observed_score, aes(x = ClusterID, y = ClusterScore, color = Type)) +
        geom_boxplot(data = random_score, aes(x = ClusterID, y = ClusterScore, color = Type)) + theme_minimal()
}

.mean_distance_score <- function(graph, communities, res_type){
    res_score <- vapply(communities, function(community){
        dist_mat <- distances(graph, v = community, to = community)
        dist_mat[is.infinite(dist_mat)] <- max(dist_mat[!is.infinite(dist_mat)])
        mean(dist_mat[lower.tri(dist_mat)])
    }, numeric(1))

    data.frame("ClusterScore" = res_score,
                "ClusterID" = names(communities),
                "Type" = res_type,
                "Type_CluID" = paste(res_type, names(communities)))
}
