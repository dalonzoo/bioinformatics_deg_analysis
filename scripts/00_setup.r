suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(janitor)
})

select <- dplyr::select
filter <- dplyr::filter
rename <- dplyr::rename
mutate <- dplyr::mutate
summarise <- dplyr::summarise
arrange <- dplyr::arrange


project_dirs <- list(
  raw = "data_raw",
  processed = "data_processed",
  tables = file.path("results", "tables"),
  plots = file.path("results", "plots"),
  reports = "reports",
  presentation = "presentation"
)

dir.create(project_dirs$raw, recursive = TRUE, showWarnings = FALSE)
dir.create(project_dirs$processed, recursive = TRUE, showWarnings = FALSE)
dir.create(project_dirs$tables, recursive = TRUE, showWarnings = FALSE)
dir.create(project_dirs$plots, recursive = TRUE, showWarnings = FALSE)
dir.create(project_dirs$reports, recursive = TRUE, showWarnings = FALSE)
dir.create(project_dirs$presentation, recursive = TRUE, showWarnings = FALSE)

dir.create(file.path(project_dirs$plots, "clinical"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dirs$plots, "thca"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dirs$plots, "enrichment"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dirs$plots, "mienturnet"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dirs$plots, "rms"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dirs$tables, "mienturnet"), recursive = TRUE, showWarnings = FALSE)

params <- list(
  project_id = "TCGA-THCA",
  case_label = "Tumor",
  control_label = "Normal",
  case_sample_code = "01",
  control_sample_code = "11",
  iqr_percentile = 0.10,
  iqr_filter_rule = "keep genes with IQR strictly greater than the percentile threshold",
  thr_fc = 2,
  thr_logfc = log2(2),
  thr_padj = 0.05,
  heatmap_top_n = 50,
  selected_gene = "LRP1B",
  rms_geo_accession = "GSE141690"
)

analysis_log_file <- file.path(project_dirs$reports, "analysis_log.md")

log_step <- function(title, details = NULL) {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
  
  text <- c(
    paste0("\n## ", title),
    paste0("Time: ", timestamp),
    if (!is.null(details)) details else character(),
    ""
  )
  
  cat(
    paste(text, collapse = "\n"),
    file = analysis_log_file,
    append = TRUE,
    sep = "\n"
  )
  
  message(title)
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(x, path, sep = "\t", quote = FALSE, na = "NA")
}

read_tsv <- function(path) {
  data.table::fread(path, sep = "\t", data.table = FALSE)
}

save_plot <- function(plot, filename, width = 8, height = 6, dpi = 300) {
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(filename, plot = plot, width = width, height = height, dpi = dpi)
}

tcga_patient_id <- function(barcode) {
  substr(barcode, 1, 12)
}

tcga_sample_type_code <- function(barcode) {
  substr(barcode, 14, 15)
}

safe_paired_t_test <- function(case_values, control_values) {
  keep <- is.finite(case_values) & is.finite(control_values)
  case_values <- case_values[keep]
  control_values <- control_values[keep]

  if (length(case_values) < 3) {
    return(NA_real_)
  }

  differences <- case_values - control_values

  if (stats::sd(differences) == 0) {
    return(NA_real_)
  }

  stats::t.test(case_values, control_values, paired = TRUE)$p.value
}

safe_unpaired_t_test <- function(case_values, control_values) {
  case_values <- case_values[is.finite(case_values)]
  control_values <- control_values[is.finite(control_values)]

  if (length(case_values) < 3 || length(control_values) < 3) {
    return(NA_real_)
  }

  if (stats::sd(case_values) == 0 && stats::sd(control_values) == 0) {
    return(NA_real_)
  }

  stats::t.test(case_values, control_values, paired = FALSE)$p.value
}

collapse_duplicate_genes <- function(expr_df, gene_col = "gene_name") {
  expr_df %>%
    filter(!is.na(.data[[gene_col]]), .data[[gene_col]] != "") %>%
    group_by(.data[[gene_col]]) %>%
    summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop") %>%
    rename(gene_symbol = .data[[gene_col]])
}

log_step(
  "00_setup loaded",
  c(
    paste0("Project: ", params$project_id),
    paste0("Comparison: ", params$case_label, " relative to ", params$control_label),
    paste0("DEG thresholds: abs(logFC) >= ", params$thr_logfc, ", FDR <= ", params$thr_padj)
  )
)
