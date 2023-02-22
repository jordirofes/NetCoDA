#'@importFrom ggplot2 ggplot geom_point geom_segment geom_vline geom_text theme_minimal theme xlab ylab scale_color_manual
#'@importFrom VennDiagram draw.pairwise.venn
#'@importFrom cowplot plot_grid
.compare_ctrs_lollipop <- function(contrast_summaries, dt_colors = c("steelblue1", "indianred1")){

    plot_data <- do.call(rbind, contrast_summaries)
    plot_data$module_term <- paste(plot_data[["moduleID"]], plot_data[["termID"]], sep = "_")
    plot_data$module_term_description <-
        paste(plot_data[["moduleID"]], plot_data[["termDescription"]], sep = "_")
    # GO_module_data <- GO_analysis_data$
    if(dim(plot_data)[1] == 0){
        #stop("No significant module terms were found, you may try reducing the thresholds")
        return(NULL)
    }

    plot_data <- plot_data[!is.na(plot_data$ModuleTerm.meanFC) & !plot_data$ModuleTerm.meanFC == "NA",]
    plot_data$ModuleTerm.meanFC <- as.numeric(plot_data$ModuleTerm.meanFC)

    # Ordering the factor
    ctrs_dt <- lapply(unique(plot_data$contrastName), function(x){
        ctrs_dt <- plot_data[plot_data$contrastName == x,]
        ctrs_dt$module_term_description[order(ctrs_dt$ModuleTerm.meanFC, decreasing = TRUE)]
    })
    names(ctrs_dt) <- unique(plot_data$contrastName)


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

    p_d <- ggplot(plot_data, aes(x = ModuleTerm.meanFC, y = module_term_description)) +
        geom_point(aes(color = contrastName), size = 8) +
        geom_segment(aes(x = 0, xend = ModuleTerm.meanFC,
                         y = module_term_description,
                         yend = module_term_description,
                         color = contrastName), alpha = 0.9, size = 1.5) +
        geom_vline(xintercept = 0) +
        geom_text(aes(x = ModuleTerm.meanFC, y = module_term_description,
                      label = round(ModuleTerm.meanFC, 1)), color = "white", size = 3.25) +
        theme_minimal() +
        theme(legend.position="bottom",
              plot.title = element_text(hjust = 0.5), axis.text.y.left = element_text(margin = margin(t = 100, b = 100, r = 10, l = 10))) +
        xlab("Mean log2 Fold-Change") +
        ylab("Module Term Description") + scale_color_manual(name = "Contrasts", labels = unique(plot_data$contrastName), values = dt_colors)

    venn_dt <- lapply(unique(plot_data$contrastName), function(x){plot_data$module_term_description[plot_data$contrastName == x]})
    names(venn_dt) <- unique(plot_data$contrastName)
    rotation_degree <- ifelse(length(set_1) < length(set_2), 180, 0)
    venn_plot <- draw.pairwise.venn(area1 = length(ctrs_dt[[2]]), area2 = length(ctrs_dt[[1]]),
                                                 cross.area = length(set_intersect), fill = dt_colors, lty = "blank",
                                                 cex = 0, label.col = c(dt_colors[1], "thistle", dt_colors[2]),
                                                 rotation.degree = rotation_degree, ind = FALSE)
    plot_grid(p_d, plot_grid(venn_plot, nrow = 8, ncol = 1), rel_widths = c(7, 1))
}

#'@title Compare contrast plots
#'@description Creates lollipop plots that compare the mean fold-change between 2 contrasts
#'@inheritParams export_results_excel
#'@param contrastList A list of length 2 vectors with the contrast to compare.
#'  These names must match the names of the contrasts in the ProteoNetExp
#'@param combinePDF A boolean that indicates if the resulting plots will be combine into a single pdf file.
#'@param dtColors A string vector of length 2 with the colors of the lollipops of each contrast.
#'@export
#'@importFrom qpdf pdf_combine
compare_contrasts_plot <- function(object, contrastList, outputDir = "./",
                                   fileName = "compared_contrasts_lollipop", combinePDF = FALSE, dtColors = c("steelblue1", "indianred1")){
    if(!all(sapply(contrastList, length) == 2)){stop("All elements from the contrast list must be of length 2")}

    contrast_names <- contrastName(object)
    contrast_vals <- unlist(contrastList)
    contrast_vals <- gsub(" ", replacement = "", x = contrast_vals)
    if(any(is.na(contrast_vals))){stop("NA values detected in the contrast list")}
    if(is.numeric(contrast_vals)){
        if(any(contrast_vals <= 0) | contrast_vals > length(contrast_names)){stop("Invalid contrast index")}
    } else{
        if(!all(contrast_vals %in% contrast_names)){stop("Invalid contrast names")}
    }

    for(contrast_vec in contrastList){
        contrast_summaries <- contrastSummary(object, contrast_vec)
        contrast_names <- contrastName(object, contrast_vec)

        term_dt <- lapply(contrast_summaries, function(x){x$termID})
        term_num <- length(intersect(term_dt[[1]], term_dt[[2]]))
        if(term_num < 20){
            plot_size <- 7
        } else if(term_num >= 20 & term_num <= 100){
            plot_size <- 15
        } else{
            plot_size <- 50
        }
        pdf(paste0(outputDir, paste0(make.names(contrast_names), collapse = "_"), "_", fileName, ".pdf"),
            width = plot_size, height = plot_size)
        print(.compare_ctrs_lollipop(contrast_summaries, dt_colors = dtColors))
        dev.off()
    }
    if(combinePDF){
        created_files <- list.files(outputDir, pattern = paste0(fileName, ".pdf"), full.names = TRUE)
        pdf_combine(created_files,
                      output = paste0(outputDir, fileName, ".pdf"))
        unlink(created_files)
    }
}
