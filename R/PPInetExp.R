PPIdb <- setClass("PPIdb", slots = list(
    "PPIigraph" = "igraph",
    "PPIcommunities" = "list",
    "databaseInfo" = "character"
))

enrichResults <- setClass("enrichResults", slots = list(
    "enrichResults" = "data.frame",
    "package" = "character"
))

PPInetExp <- setClass("PPInetExp", slots = list(
    "experimentalData" = "SummarizedExperiment",
    "PPIdb" = "PPIdb",
    "enrichResults" = "enrichResults",
    "contrastList" = "list",
    "processingInfo" = "list"
))


