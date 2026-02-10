cran_packages <- c(
  "ape",
  "ceRNAnetsim",
  "corrplot",
  "cowplot",
  "data.table",
  "dplyr",
  "DT",
  "english",
  "ggbeeswarm",
  "ggnewscale",
  "ggplot2",
  "ggpubr",
  "ggraph",
  "ggridges",
  "gplots",
  "hrbrthemes",
  "igraph",
  "mlbench",
  "paletteer",
  "progressr",
  "purrr",
  "qusage",
  "RColorBrewer",
  "readxl",
  "reshape2",
  "rlang",
  "rpart",
  "rpart.plot",
  "rsample",
  "shiny",
  "Seurat",
  "SPARSim",
  "stringr",
  "tibble",
  "tidymodels",
  "tidyr",
  "tidyverse",
  "umap",
  "UpSetR",
  "viridis"
)

bioc_packages <- c(
  "BiocManager",
  "DESeq2",
  "EnrichmentBrowser",
  "KEGGREST",
  "org.Hs.eg.db"
)

install_if_missing <- function(pkgs, repo = "https://cloud.r-project.org") {
  missing <- pkgs[!pkgs %in% rownames(installed.packages())]
  if (length(missing) == 0) {
    return(invisible(TRUE))
  }
  install.packages(missing, repos = repo)
}

install_if_missing(cran_packages)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

BiocManager::install(bioc_packages, ask = FALSE, update = FALSE)
