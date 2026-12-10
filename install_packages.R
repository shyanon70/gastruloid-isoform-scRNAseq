# Install the R packages used by the analysis notebooks.
# Thesis analysis used R with Seurat v5.0.3 and destiny v3.22.0.

cran <- c(
  "Seurat", "dplyr", "tidyr", "tibble", "stringr", "reshape2", "ggplot2",
  "patchwork", "ggsci", "ggnewscale", "ggvenn", "scales", "RColorBrewer",
  "viridis", "pheatmap", "circlize", "UpSetR", "future", "harmony",
  "remotes", "BiocManager",
  # only for extras/jsd_interactive_explainer.Rmd
  "flexdashboard", "shiny", "bslib"
)
install.packages(setdiff(cran, rownames(installed.packages())))

bioc <- c(
  "biomaRt", "rtracklayer", "GenomicRanges", "ComplexHeatmap", "destiny",
  "clusterProfiler", "org.Hs.eg.db", "GO.db", "AnnotationDbi"
)
BiocManager::install(setdiff(bioc, rownames(installed.packages())))

# ScIsoX (Wu & Schmitz, 2025, Genome Biology 26:289), MIT license
# https://github.com/ThaddeusWu/ScIsoX  (archived: doi:10.5281/zenodo.16569859)
remotes::install_github("ThaddeusWu/ScIsoX")
