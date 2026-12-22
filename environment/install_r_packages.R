#!/usr/bin/env Rscript
# Install the R packages used by the downstream scripts when R is not managed
# by the conda environment (or when you want to update packages manually).
#
# Usage:
#   Rscript environment/install_r_packages.R

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_packages <- c("argparse", "ggplot2", "pheatmap")
installed <- rownames(installed.packages())
to_install <- setdiff(cran_packages, installed)
if (length(to_install) > 0) {
  install.packages(to_install, dependencies = TRUE)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_packages <- c(
  "DESeq2", "edgeR", "limma",
  "clusterProfiler", "fgsea", "GO.db"
)
for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
}

cat("\nR package installation finished.\n")
cat("Installed CRAN packages:", paste(cran_packages, collapse = ", "), "\n")
cat("Installed Bioconductor packages:", paste(bioc_packages, collapse = ", "), "\n")
