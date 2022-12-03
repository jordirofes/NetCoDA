#'@export
#'@importFrom ggplot2 ggplot geom_point geom_segment geom_vline geom_text theme_minimal theme xlab ylab scale_color_manual
#'@importFrom VennDiagram draw.pairwise.venn
.compare_ctrs_lollipop <- function(GO_analysis_data_list, dt_colors = c("steelblue1", "indianred1")){

    plot_data <-  lapply(GO_analysis_data_list, function(x){
        x[["data_summary"]]$GO_Module_data
    })
    plot_data <- do.call(rbind, plot_data)
    plot_data$module_term <- paste(plot_data[["module"]], plot_data[["term_id"]], sep = "_")
    plot_data$module_term_description <-
        paste(plot_data[["module"]], plot_data[["term_description"]], sep = "_")
    # GO_module_data <- GO_analysis_data$
    if(dim(plot_data)[1] == 0){
        #stop("No significant module terms were found, you may try reducing the thresholds")
        return(NULL)
    }

    plot_data <- plot_data[!is.na(plot_data$data_fc) & !plot_data$data_fc == "NA",]
    plot_data$mean_fc <- as.numeric(plot_data$mean_fc)

    # Ordering the factor
    ctrs_dt <- lapply(unique(plot_data$contrast), function(x){
        ctrs_dt <- plot_data[plot_data$contrast == x,]
        ctrs_dt$module_term_description[order(ctrs_dt$mean_fc, decreasing = TRUE)]
    })
    names(ctrs_dt) <- unique(plot_data$contrast)


    if(length(ctrs_dt) == 0){return(NULL)}
    if(length(ctrs_dt) == 1){
        ctrs_dt[[2]] <- character(0)
        dt_colors[2] <- "white"
    }
    set_1 <- setdiff(ctrs_dt[[2]], ctrs_dt[[1]])
    set_2 <- setdiff(ctrs_dt[[1]], ctrs_dt[[2]])
    set_intersect <- intersect(ctrs_dt[[1]], ctrs_dt[[2]])
    # Vector of GO terms ordered for plotting
    ordered_dt <- c(set_1, set_2, set_intersect)
    # Factor of ordered GO terms
    plot_data$module_term_description <- factor(plot_data$module_term_description, levels = ordered_dt, ordered = TRUE)

    p_d <- ggplot(plot_data, aes(x = mean_fc, y = module_term_description)) +
        geom_point(aes(color = contrast), size = 8) +
        geom_segment(aes(x = 0, xend = mean_fc,
                         y = module_term_description,
                         yend = module_term_description,
                         color = contrast), alpha = 0.9, size = 1.5) +
        geom_vline(xintercept = 0) +
        geom_text(aes(x = mean_fc, y = module_term_description,
                      label = round(mean_fc, 1)), color = "white", size = 3.25) +
        theme_minimal() +
        theme(legend.position="bottom",
              plot.title = element_text(hjust = 0.5), axis.text.y.left = element_text(margin = margin(t = 100, b = 100, r = 10, l = 10))) +
        xlab("Mean log2 Fold-Change") +
        ylab("Module Term Description") + scale_color_manual(name = "Contrasts", labels = unique(plot_data$contrast), values = dt_colors)

    venn_dt <- lapply(unique(plot_data$contrast), function(x){plot_data$module_term_description[plot_data$contrast == x]})
    names(venn_dt) <- unique(plot_data$contrast)
    rotation_degree <- ifelse(length(set_1) < length(set_2), 180, 0)
    venn_plot <- draw.pairwise.venn(area1 = length(ctrs_dt[[2]]), area2 = length(ctrs_dt[[1]]),
                                                 cross.area = length(set_intersect), fill = dt_colors, lty = "blank",
                                                 cex = 0, label.col = c(dt_colors[1], "thistle", dt_colors[2]),
                                                 rotation.degree = rotation_degree, ind = FALSE)
    plot_grid(p_d, plot_grid(venn_plot, nrow = 8, ncol = 1), rel_widths = c(7, 1))
}

#'@export
#'@importFrom qpdf pdf_combine
compare_contrasts_plot <- function(GO_contrast_list, contrast_list, output_dir, output_name = "compared_contrasts_lollipop.pdf",
                                   simplify_go = TRUE, combine_pdf = FALSE, ...){
    if(!all(sapply(contrast_list, length) == 2)){stop("All elements from the contrast list must be of length 2")}

    contrast_vals <- unlist(contrast_list)
    if(any(is.na(contrast_vals))){stop("NA values detected in the contrast list")}

    if(is.numeric(contrast_vals)){
        if(any(contrast_vals <= 0) | contrast_vals > length(GO_contrast_list)){stop("Invalid contrast index")}
    } else{
        if(!all(contrast_vals %in% names(GO_contrast_list))){stop("Invalid contrast names")}
    }

    for(contrast_vec in contrast_list){
        GO_contrast_dt <- GO_contrast_list[contrast_vec]
        term_num <- length(unique(unlist(sapply(GO_contrast_dt, function(x){x$p_val_summary$GO_Uniprot}))))
        if(term_num < 20){
            plot_size <- 7
        } else if(term_num >= 20 & term_num <= 100){
            plot_size <- 15
        } else{
            plot_size <- 50
        }
        pdf(paste0(output_dir, paste0(names(GO_contrast_dt), collapse = "_"), "_", output_name),
            width = plot_size, height = plot_size)
        print(.compare_ctrs_lollipop(GO_contrast_dt, ...))
        dev.off()
    }
    if(combine_pdf){
        created_files <- list.files(output_dir, pattern = output_name, full.names = TRUE)
        pdf_combine(created_files,
                      output = paste0(output_dir, output_name))
        unlink(created_files)
    }
}
