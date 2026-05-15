cran_packages <- c(
  "tidyverse",
  "data.table",
  "janitor",
  "ggplot2",
  "ggrepel",
  "pheatmap",
  "RColorBrewer",
  "enrichR",
  "survival",
  "survminer",
  "openxlsx",
  "readxl",
  "knitr",
  "rmarkdown"
)

bioc_packages <- c(
  "TCGAbiolinks",
  "SummarizedExperiment",
  "DESeq2",
  "GEOquery",
  "limma",
  "AnnotationDbi",
  "org.Hs.eg.db"
)

install_if_missing <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    install.packages(missing)
  }
}

install_if_missing(cran_packages)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

missing_bioc <- bioc_packages[
  !vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_bioc) > 0) {
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}

message("Package check completed.")
