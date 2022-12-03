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

.calculate_fc_distance <- function(data_fc, data_names, distMatrix, max_dist,
                                  ntries, random, full_dt, distance_score){
    ctrs_name <- colnames(data_fc)
    found_prots <- rownames(distMatrix) %in% data_names
    observedMatrix <- distMatrix[found_prots, found_prots]
    data_fc <- lapply(rownames(observedMatrix), function(x){data_fc[data_names == x,]})
    data_fc <- as.data.frame(do.call(rbind, data_fc))
    colnames(data_fc) <- ctrs_name
    rownames(data_fc) <- rownames(observedMatrix)

    switch(distance_score,
        "fold change" = {
            ctrs_names <- colnames(data_fc)
            ### Iterates along each group comparison
            fc_mean_dist <- lapply(seq_along(data_fc), function(comp){
                ctrs_name <- ctrs_names[comp]
                ctrs_dt <- data_fc[,comp]

                dt <- .fc_diff_mat_calc(fc_vec = ctrs_dt)

                ### Calculates the observed fold change distribution or statistics
                std_dist <- .calc_observed_fc_dist(dt = dt, distMatrix = observedMatrix,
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
            std_dist <- .calc_observed_fc_dist(dt = dt, distMatrix = observedMatrix,
                                              max_dist = max_dist, full_dt = full_dt,
                                              class = "correlation", type = "Experimental",
                                              rep_id = "correlation")
            ### For each repetition searches the fold changes for each distance
            if(random){
                fc_dt <- .calc_random_fc_dist(dt = dt, distMatrix = distMatrix,
                                             class = "correlation", full_dt = full_dt,
                                             ntries = ntries, max_dist = max_dist)
                std_dist <- rbind(fc_dt, std_dist)
            }
            std_dist
        }
    )
}
#'@importFrom ggplot2 ggplot xlab ylab geom_violin geom_boxplot theme_minimal geom_errorbar geom_point geom_line facet_grid scale_color_manual
.fc_distance_plot <- function(mean_fc_dt, color = "Class", group = "Id", max_dist = 20, random,
                             distribution = FALSE, violin = TRUE, palette = FALSE){
    plot_data <- subset(mean_fc_dt, as.numeric(Distance) <= max_dist)
    if(palette){
        if(length(unique(mean_fc_dt[[color]])) <= 8){
            col_palette <- RColorBrewer::brewer.pal(n = length(unique(mean_fc_dt[color])), name = "Dark2")
        } else if(length(unique(mean_fc_dt[[color]])) > 8){
            warning("Not enough palette colors, using the defaults")
            palette <- FALSE
        }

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
    if(distribution){
        plot <- ggplot(data = plot_data, aes(x = as.factor(Distance),
                                         y = as.numeric(abs(FCdiff)),
                                         color = .data[[color]])) + theme_minimal() + ylab("Distance") +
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
            geom_point() + geom_line()
    }
    if(palette){
        plot <- plot + scale_colour_manual(values = col_palette)
    }
    if(random){
        plot <- plot + facet_grid(cols = vars(.data[["Class"]]))
    }
    return(plot)
}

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
#'@returns A ggplot with the absolute mean fold-change difference at each distance
#'of the PPI and optionally the data used to plot it

calc_fc_distance_plot <- function(data_fc, data_names, prot_graph, max_dist = 7, random = TRUE,
                                  ntries = 50, distribution = FALSE, violin = FALSE,
                                  return_dt = FALSE, palette = FALSE, distance_score = "fold change"){
    is_num <- sapply(data_fc,function(x){
        is.numeric(x)
    })
    # Checks where are the data names
    if("only" %in% data_names & length(which(!is_num)) == 1){
        data_names <- which(!is_num)
        data_names <- data_fc[[data_names]]
    } else if((is.numeric(data_names) | is.character(data_names)) & length(data_names) == 1){
        data_names <- data_names
        data_names <- data_fc[[data_names]]
    } else if(is.character(data_names) & length(data_names) != 1){
        data_names <- data_names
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
    data_fc <- data_fc[is_num]
    # We subset the data with the proteins found in the network
    data_fc <- subset(data_fc, data_names %in% rownames(distMatrix))

    data_names <- data_names[data_names %in% rownames(distMatrix)]
    rownames(data_fc) <- data_names

    mean_fc_dt <- .calculate_fc_distance(data_fc = data_fc, data_names = data_names,
        distMatrix = distMatrix, max_dist = max_dist, ntries = ntries,
        random = random, full_dt = distribution, distance_score = distance_score)

    mean_fc_dist_plot <- .fc_distance_plot(mean_fc_dt = mean_fc_dt, max_dist = max_dist,
                                        random = random, distribution = distribution,
                                        violin = violin, palette = palette)
    if(return_dt){
        return(list(mean_fc_dt, mean_fc_dist_plot))
    }
    return(mean_fc_dist_plot)
}
