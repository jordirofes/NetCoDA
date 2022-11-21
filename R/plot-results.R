#### Final Plots/Results ####

#'@export
results_plot <- function(module_analysis_results, univariate_results,
                         simplify_go = TRUE, ontology, univariate_comp = TRUE, output_dir,
                         sig_test_threshold = 1/3, sig_test = c("GO_module", "module", "GO_network"),
                         compare_contrasts = FALSE, compare_contrasts_list){

    summarized_results <- lapply(module_analysis_results,
                                 ProteoNet:::summarize_go_module_analysis,
                                 sig_test_threshold = sig_test_threshold, sig_test = sig_test)
    cols_ordered <- c("contrast", "module", "term_id", "term_description",
                          "module_sig", "go_term_sig", "go_module_sig",
                          "Module_mean_FC", "GO_Module_mean_FC", "GO_module_adj_pvalue",
                          "Module_adj_pvalue", "GO_Term_mean_FC", "GO_Term_adj_pvalue",
                          "significant_module_terms", "significant_go_module_terms_num")
    ppi_results <- lapply(summarized_results, function(contrast){
        contrast$p_val_summary <- contrast$p_val_summary[,cols_ordered]
        contrast$p_val_summary$GO_Uniprot <- contrast$data_summary$GO_Module_data$data_names
        return(contrast)
    })
    export_results_excel(lapply(ppi_results, function(contrast){contrast$p_val_summary}), dt_dir,
                         file_name = "Unfiltered_Results")

    ppi_results <- lapply(ppi_results, function(contrast){
        keep_GOs <- !contrast$p_val_summary$go_term_sig
        contrast$data_summary <- lapply(contrast$data_summary, function(dt){
            dt[keep_GOs,]
        })
        contrast$p_val_summary <- contrast$p_val_summary[keep_GOs,]
        return(contrast)
    })

    if(univariate_comp){
        pdf(paste0(output_dir, "venn_diagram_GO_ORA_PPI_all_bg.pdf"))
        for(x in seq_along(ppi_results)){
            ctrs_results <- ppi_results[[x]]
            univariate_dt <- univariate_results[[x]]

            print(go_overlap_venn(GO_analysis_data = ctrs_results,
                                  univariate_results = univariate_dt,
                                  ctrs_name = names(ppi_results)[x],
                                  enrich_test = "ora"))
        }
        dev.off()

        pdf(paste0(output_dir, "venn_diagram_GO_GSEA_PPI_all_bg.pdf"))
        for(x in seq_along(ppi_results)){
            ctrs_results <- ppi_results[[x]]
            univariate_dt <- univariate_results[[x]]

            print(go_overlap_venn(GO_analysis_data = ctrs_results,
                                  univariate_results = univariate_dt,
                                  ctrs_name = names(ppi_results)[x],
                                  enrich_test = "gsea"))
        }
        dev.off()

        pdf(paste0(output_dir, "venn_diagram_Uniprot_univariant_PPI_all_bg.pdf"))
        for(x in seq_along(ppi_results)){
            ctrs_results <- ppi_results[[x]]
            univariate_dt <- univariate_results[[x]]
            print(uniprot_overlap_venn(ctrs_results, univariate_dt, names(ppi_results)[x]))
        }
        dev.off()

        pdf(paste0(output_dir, "distribution_fc_all_bg.pdf"))
        for(x in seq_along(module_analysis_results)){
            ctrs_results <- module_analysis_results[[x]]

            univariate_dt <- univariate_results[[x]]

            print(fc_distribution(GO_analysis_data = ctrs_results,
                                test_plot = c("GO_module_results", "Univariate"),
                                univariate_results = univariate_dt, ctrs_name = names(module_analysis_results)[x]))
        }
        dev.off()
    }

    if(params$simplify_go){
        ppi_results <- lapply(ppi_results, function(dt){
            if(nrow(dt$p_val_summary) == 0){return(dt)}
            specific_module_go <- lapply(unique(dt$p_val_summary$module), function(module_id){

                module_dt <- dt$p_val_summary[dt$p_val_summary$module == module_id,]
                specific_go <- ProteoNet:::simplify_go_vector(go_vector = module_dt$term_id,
                                           ontology = tolower(ontology), go_type = "in")
                specific_go_dt <- module_dt[module_dt$term_id %in% specific_go,]
                paste(specific_go_dt$module, specific_go_dt$term_id)
            })
            specific_module_go <- unlist(specific_module_go)
            module_go <- paste(dt$p_val_summary$module, dt$p_val_summary$term_id)
            keep_go <- module_go %in% specific_module_go

            dt$p_val_summary <- dt$p_val_summary[keep_go,]
            dt$data_summary <- lapply(dt$data_summary, function(x){
                x[keep_go,]
            })
            return(dt)
        })
    }

    for (i in seq_along(ppi_results)){
        contrs_results <- ppi_results[[i]]
        univariate_sig <- univariate_results[[i]]

        pdf(paste0(output_dir, "violin_plot_results_filtered",
                   names(ppi_results)[i], ".pdf"))
        print(significant_violin_plot(contrs_results, univariate_sig = univariate_sig))
        dev.off()
    }
    for (i in seq_along(ppi_results)){
        contrs_results <- ppi_results[[i]]
        pdf(paste0(output_dir, "violin_module_plot_results_",
                   names(ppi_results)[i], ".pdf"))
        print(significant_module_violin_plot(contrs_results))
        dev.off()
    }

    export_results_excel(lapply(ppi_results, function(contrast){contrast$p_val_summary}), dt_dir, "PPI_Results")

    if(compare_contrasts){
        compare_contrasts_plot(ppi_results,
                               contrast_list = compare_contrasts_list,
                               output_dir = output_dir,
                               combine_pdf = TRUE)
    }
}
