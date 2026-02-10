Fuzzy Framework

Overview

- Collection of R scripts, R Markdown analyses, and notebooks for fuzzifier workflows and related analyses.

Repository Structure

- `App_DimensionExplorer/`: Shiny app for high-dimensional exploration and DESeq2-based analyses.
- `Fuzzy_DEmethod/`: Differential expression method experiments and inputs/outputs.
- `Dataset_Sparsim/`: SPARSim simulation runs and artifacts.
- `Dataset_TCGA/`: TCGA data processing and analyses.
- `FlowSets_examples/`: FlowSets notebooks and example workflows.
- `Dataset_Reschke_Yeast/`: Fuzzifier pipeline based on the Reschke workflow.
- `Fuzzifier_tidyverse/`: Tidyverse-based fuzzifier utilities and scripts.
- `Fuzzy_evaluation/`: Shared plotting helpers and figures.
- `Dataset_Hesse_Granulopoiesis/`: Hesse dataset analyses and notebooks.
- `Dataset_Receptor/`: Receptor-related datasets and scripts.

Setup

- R 4.x recommended.
- Install required R packages listed below.

R Packages (from library/require calls)

- BiocManager
- DESeq2
- DT
- EnrichmentBrowser
- GGally
- KEGGREST
- RColorBrewer
- SPARSim
- Seurat
- UpSetR
- ape
- ceRNAnetsim
- corrplot
- cowplot
- data.table
- dplyr
- english
- ggbeeswarm
- ggnewscale
- ggplot2
- ggpubr
- ggraph
- ggridges
- gplots
- hrbrthemes
- igraph
- mlbench
- org.Hs.eg.db
- paletteer
- progressr
- purrr
- qusage
- readxl
- reshape2
- rlang
- rpart
- rpart.plot
- rsample
- stringr
- tibble
- tidymodels
- tidyr
- tidyverse
- umap
- viridis

Data

- All data files were removed for repository upload. Provide inputs in local folders and keep paths relative to the repo.
- See `LARGE_FILES.md` for large files that are explicitly ignored for the Github upload.

Examples

- `FlowSets_examples/Blue_tit_example.ipynb` shows a FlowSets analysis walkthrough on blue tit data.
- `Dataset_Reschke_Yeast/reschke_fuzzifier.Rmd` shows the Reschke fuzzifier pipeline.
