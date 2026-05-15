source(file.path("scripts", "00_setup.R"))

log_step("02_de_thca_course_pipeline started")

prepared <- readRDS(file.path(project_dirs$processed, "thca_prepared.rds"))

expr_raw <- prepared$expression
metadata <- prepared$metadata

normal_metadata <- metadata %>%
  filter(condition == params$control_label) %>%
  arrange(patient_id)

tumor_metadata <- metadata %>%
  filter(condition == params$case_label) %>%
  arrange(patient_id)

if (!identical(normal_metadata$patient_id, tumor_metadata$patient_id)) {
  stop("Normal and tumor samples are not paired in the same patient order.")
}

control_mat_raw <- expr_raw[, normal_metadata$sample_barcode, drop = FALSE]
case_mat_raw <- expr_raw[, tumor_metadata$sample_barcode, drop = FALSE]

mean_control_raw <- rowMeans(control_mat_raw, na.rm = TRUE)
mean_case_raw <- rowMeans(case_mat_raw, na.rm = TRUE)

keep_nonzero <- !(mean_control_raw == 0 & mean_case_raw == 0)

control_mat_nonzero <- control_mat_raw[keep_nonzero, , drop = FALSE]
case_mat_nonzero <- case_mat_raw[keep_nonzero, , drop = FALSE]

expr_nonzero <- cbind(control_mat_nonzero, case_mat_nonzero)
expr_log <- log2(expr_nonzero + 1)

iqr_values <- apply(expr_log, 1, IQR, na.rm = TRUE)
iqr_threshold <- as.numeric(quantile(iqr_values, probs = params$iqr_percentile, na.rm = TRUE))

keep_iqr <- iqr_values > iqr_threshold

expr_log_filtered <- expr_log[keep_iqr, , drop = FALSE]

control_mat_log <- expr_log_filtered[, normal_metadata$sample_barcode, drop = FALSE]
case_mat_log <- expr_log_filtered[, tumor_metadata$sample_barcode, drop = FALSE]

mean_control_log <- rowMeans(control_mat_log, na.rm = TRUE)
mean_case_log <- rowMeans(case_mat_log, na.rm = TRUE)

logFC <- mean_case_log - mean_control_log

pvalue <- vapply(
  rownames(expr_log_filtered),
  function(gene) {
    safe_paired_t_test(
      case_values = case_mat_log[gene, ],
      control_values = control_mat_log[gene, ]
    )
  },
  numeric(1)
)

padj <- p.adjust(pvalue, method = "fdr")

all_tested <- tibble(
  gene_symbol = rownames(expr_log_filtered),
  mean_normal_log2 = mean_control_log,
  mean_tumor_log2 = mean_case_log,
  logFC = logFC,
  pvalue = pvalue,
  padj = padj,
  iqr = iqr_values[rownames(expr_log_filtered)]
) %>%
  mutate(
    deg = !is.na(padj) & abs(logFC) >= params$thr_logfc & padj <= params$thr_padj,
    deg_direction = case_when(
      deg & logFC > 0 ~ "up",
      deg & logFC < 0 ~ "down",
      TRUE ~ "not_deg"
    )
  ) %>%
  arrange(padj, desc(abs(logFC)))

degs <- all_tested %>%
  filter(deg)

gene_filter_counts <- tibble(
  step = c(
    "imported_gene_symbols",
    "after_zero_mean_filter",
    "after_iqr_filter",
    "final_degs"
  ),
  n_genes = c(
    nrow(expr_raw),
    nrow(expr_nonzero),
    nrow(expr_log_filtered),
    nrow(degs)
  )
)

deg_summary <- degs %>%
  count(deg_direction, name = "n_genes") %>%
  arrange(deg_direction)

analysis_parameters <- tibble(
  parameter = c(
    "comparison_direction",
    "case_label",
    "control_label",
    "paired_analysis",
    "n_common_patients",
    "iqr_percentile",
    "iqr_threshold",
    "iqr_filter_rule",
    "thr_fc",
    "thr_logfc",
    "thr_padj",
    "test_type"
  ),
  value = c(
    "Tumor relative to normal",
    params$case_label,
    params$control_label,
    TRUE,
    nrow(normal_metadata),
    params$iqr_percentile,
    iqr_threshold,
    params$iqr_filter_rule,
    params$thr_fc,
    params$thr_logfc,
    params$thr_padj,
    "paired Student t-test on matched tumor-normal patients"
  )
)

write_tsv(all_tested, file.path(project_dirs$tables, "thca_all_tested_genes.tsv"))
write_tsv(degs, file.path(project_dirs$tables, "thca_degs.tsv"))
write_tsv(gene_filter_counts, file.path(project_dirs$tables, "thca_gene_filter_counts.tsv"))
write_tsv(deg_summary, file.path(project_dirs$tables, "thca_deg_summary.tsv"))
write_tsv(analysis_parameters, file.path(project_dirs$tables, "thca_analysis_parameters.tsv"))

write_tsv(
  tibble(gene_symbol = names(iqr_values), iqr = iqr_values),
  file.path(project_dirs$tables, "thca_iqr_values.tsv")
)

saveRDS(
  list(
    expr_raw = expr_raw,
    metadata = metadata,
    normal_metadata = normal_metadata,
    tumor_metadata = tumor_metadata,
    expr_log = expr_log,
    expr_log_filtered = expr_log_filtered,
    all_tested = all_tested,
    degs = degs,
    gene_filter_counts = gene_filter_counts,
    deg_summary = deg_summary,
    analysis_parameters = analysis_parameters,
    params = params
  ),
  file.path(project_dirs$processed, "thca_analysis_state.rds")
)

log_step(
  "02_de_thca_course_pipeline completed",
  c(
    paste0("Imported gene symbols: ", nrow(expr_raw)),
    paste0("After zero-mean filter: ", nrow(expr_nonzero)),
    paste0("IQR threshold: ", iqr_threshold),
    paste0("After IQR filter: ", nrow(expr_log_filtered)),
    paste0("Final DEGs: ", nrow(degs)),
    paste0("Up DEGs: ", sum(degs$deg_direction == "up")),
    paste0("Down DEGs: ", sum(degs$deg_direction == "down"))
  )
)

print(gene_filter_counts)
print(deg_summary)
print(head(degs, 10))
