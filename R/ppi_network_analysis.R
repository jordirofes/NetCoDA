





# For each ontology, get a list of terms at each level from 1:14
# Note: This fails to get terms from level 15 and above for some reason.
# Levels are defined here: https://david.ncifcrf.gov/content.jsp?file=FAQs.html#9
#
# onts <- c("BP", "CC", "MF")[1]

# Create a list of 3 lists


# Recommended to save ont_list

# x is an object of class gseaResult, in this case
# ont <- x@setType # Use x@setType for GSEA results and x@ontology for SEA results
#
# # For each ID, get the levels where it appears.
# # Also get the first (most general) level where it appears.
# ont_list <- lapply(onts, function(ont){
#     # For levels 1-14, get the GO terms
#     lapply(1:14, function(level) {
#         clusterProfiler:::getGOLevel(ont, level)
#     })
# })
# # Set the names to easily access elements later
# names(ont_list) <- onts

simplify_by_go_level <- function(table, ont = "BP", ontology_list){
    table %<>%
        mutate(
            # All levels
            GO_levels = sapply(ID, function(ID) {
            # Alternatively, use min(which(...)) to just get the most general level
            which(
                unlist(lapply(ontology_list[[ont]], function(s) ID %in% s))
                )
            }),
            # Most general level (lowest value)
            first_GO_level = unlist(lapply(GO_levels, min))
        )
    # If GO terms have a high similarity, select the more general one
    simplify(table, cutoff = 0.7, by = "first_GO_level", select_fun = min)
}


