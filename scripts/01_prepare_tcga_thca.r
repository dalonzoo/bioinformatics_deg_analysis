source(file.path("scripts", "00_setup.R"))

log_step("01_prepare_tcga_thca started")

expr_path <- file.path("data_raw", "course", "matrix_RNAseq_THCA.txt")
clin_path <- file.path("data_raw", "course", "clinical_thca.txt")

if (!file.exists(expr_path)) {
  stop("Expression file not found: ", expr_path)
}

if (!file.exists(clin_path)) {
  stop("Clinical file not found: ", clin_path)
}

expr_raw <- data.table::fread(expr_path, data.table = FALSE, check.names = FALSE)
clinical_raw <- data.table::fread(clin_path, data.table = FALSE)

sample_barcodes <- names(expr_raw)[-1]

gene_info <- tibble(raw_id = expr_raw[[1]]) %>%
  separate(raw_id, into = c("gene_symbol", "ensembl_id"), sep = "\\|", remove = FALSE, fill = "right") %>%
  mutate(
    gene_symbol = na_if(gene_symbol, ""),
    ensembl_id = na_if(ensembl_id, "")
  )

expr_values <- expr_raw[, -1, drop = FALSE]
expr_values <- as.data.frame(lapply(expr_values, as.numeric), check.names = FALSE)
names(expr_values) <- sample_barcodes

expr_with_genes <- bind_cols(
  gene_info %>% select(gene_symbol, ensembl_id, raw_id),
  expr_values
) %>%
  filter(!is.na(gene_symbol), gene_symbol != "")

expr_collapsed <- expr_with_genes %>%
  group_by(gene_symbol) %>%
  summarise(across(where(is.numeric), \(x) mean(x, na.rm = TRUE)), .groups = "drop")

expr_mat <- expr_collapsed %>%
  column_to_rownames("gene_symbol") %>%
  as.matrix()

colnames(expr_mat) <- sample_barcodes

sample_metadata_all <- tibble(
  sample_barcode = colnames(expr_mat),
  patient_id = tcga_patient_id(sample_barcode),
  sample_type_code = tcga_sample_type_code(sample_barcode),
  condition = case_when(
    sample_type_code == params$case_sample_code ~ params$case_label,
    sample_type_code == params$control_sample_code ~ params$control_label,
    TRUE ~ "Other"
  )
)

sample_metadata_primary_normal <- sample_metadata_all %>%
  filter(condition %in% c(params$control_label, params$case_label))

matched_patients <- sample_metadata_primary_normal %>%
  distinct(patient_id, condition) %>%
  count(patient_id, name = "n_conditions") %>%
  filter(n_conditions == 2) %>%
  select(patient_id)

matched_metadata <- sample_metadata_primary_normal %>%
  semi_join(matched_patients, by = "patient_id") %>%
  arrange(patient_id, condition)

normal_samples <- matched_metadata %>%
  filter(condition == params$control_label) %>%
  arrange(patient_id)

tumor_samples <- matched_metadata %>%
  filter(condition == params$case_label) %>%
  arrange(patient_id)

common_patients <- intersect(normal_samples$patient_id, tumor_samples$patient_id)

normal_samples <- normal_samples %>%
  filter(patient_id %in% common_patients) %>%
  arrange(patient_id)

tumor_samples <- tumor_samples %>%
  filter(patient_id %in% common_patients) %>%
  arrange(patient_id)

if (!identical(normal_samples$patient_id, tumor_samples$patient_id)) {
  stop("Matched normal and tumor samples are not aligned by patient_id.")
}

analysis_samples <- c(normal_samples$sample_barcode, tumor_samples$sample_barcode)

expr_analysis_mat <- expr_mat[, analysis_samples, drop = FALSE]

sample_metadata_analysis <- bind_rows(normal_samples, tumor_samples) %>%
  mutate(
    condition = factor(condition, levels = c(params$control_label, params$case_label))
  )

gene_annotation <- gene_info %>%
  distinct(gene_symbol, ensembl_id, raw_id) %>%
  filter(!is.na(gene_symbol))

clinical_clean <- clinical_raw %>%
  clean_names()

write_tsv(gene_annotation, file.path(project_dirs$processed, "thca_gene_annotation.tsv"))
write_tsv(clinical_clean, file.path(project_dirs$processed, "thca_clinical_raw.tsv"))
write_tsv(sample_metadata_all, file.path(project_dirs$processed, "thca_sample_metadata_all.tsv"))
write_tsv(sample_metadata_primary_normal, file.path(project_dirs$processed, "thca_sample_metadata_all_primary_normal.tsv"))
write_tsv(sample_metadata_analysis, file.path(project_dirs$processed, "thca_sample_metadata_analysis.tsv"))

write_tsv(
  tibble(patient_id = common_patients),
  file.path(project_dirs$processed, "thca_matched_patients.tsv")
)

expr_analysis_out <- expr_analysis_mat %>%
  as.data.frame(check.names = FALSE) %>%
  rownames_to_column("gene_symbol")

write_tsv(
  expr_analysis_out,
  file.path(project_dirs$processed, "thca_expression_analysis_matrix.tsv")
)

saveRDS(
  list(
    expression = expr_analysis_mat,
    metadata = sample_metadata_analysis,
    clinical = clinical_clean,
    gene_annotation = gene_annotation,
    params = params
  ),
  file.path(project_dirs$processed, "thca_prepared.rds")
)

sample_counts <- sample_metadata_analysis %>%
  count(condition, name = "n_samples")

write_tsv(sample_counts, file.path(project_dirs$tables, "thca_analysis_sample_counts.tsv"))

log_step(
  "01_prepare_tcga_thca completed",
  c(
    paste0("Input rows/features: ", nrow(expr_raw)),
    paste0("Unique gene symbols after collapsing duplicates: ", nrow(expr_analysis_mat)),
    paste0("Total matrix samples: ", length(sample_barcodes)),
    paste0("Primary tumor / solid normal samples: ", nrow(sample_metadata_primary_normal)),
    paste0("Matched patients: ", length(common_patients)),
    paste0("Normal samples in analysis: ", sum(sample_metadata_analysis$condition == params$control_label)),
    paste0("Tumor samples in analysis: ", sum(sample_metadata_analysis$condition == params$case_label))
  )
)

message("Prepared THCA data saved in data_processed/.")
print(sample_counts)
