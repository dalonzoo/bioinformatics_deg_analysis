source(file.path("scripts", "00_setup.R"))

suppressPackageStartupMessages({
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
})

log_step("03_visualize_thca started")

state <- readRDS(file.path(project_dirs$processed, "thca_analysis_state.rds"))

expr_log_filtered <- state$expr_log_filtered
metadata <- as_tibble(as.data.frame(state$metadata))
normal_metadata <- as_tibble(as.data.frame(state$normal_metadata))
tumor_metadata <- as_tibble(as.data.frame(state$tumor_metadata))
all_tested <- as_tibble(as.data.frame(state$all_tested))
degs <- as_tibble(as.data.frame(state$degs))

plot_manifest <- tibble(
  plot_name = character(),
  path = character(),
  description = character()
)

add_manifest <- function(name, path, description) {
  plot_manifest <<- bind_rows(
    plot_manifest,
    tibble(plot_name = name, path = path, description = description)
  )
}

sample_counts <- metadata %>%
  count(condition, name = "n_samples")

p_condition <- ggplot(sample_counts, aes(x = condition, y = n_samples, fill = condition)) +
  geom_col(width = 0.65, color = "grey20") +
  geom_text(aes(label = n_samples), vjust = -0.4, size = 4) +
  scale_fill_manual(values = c("Normal" = "#4E79A7", "Tumor" = "#E15759")) +
  labs(
    title = "TCGA-THCA matched samples",
    x = NULL,
    y = "Number of samples"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none")

condition_png <- file.path(project_dirs$plots, "clinical", "thca_condition_counts.png")
condition_pdf <- file.path(project_dirs$plots, "clinical", "thca_condition_counts.pdf")

save_plot(p_condition, condition_png, width = 5.5, height = 4)
save_plot(p_condition, condition_pdf, width = 5.5, height = 4)

add_manifest(
  "condition_counts",
  condition_png,
  "Counts of matched normal and tumor samples used in the paired analysis."
)

clinical <- read_tsv(file.path(project_dirs$processed, "thca_clinical_raw.tsv"))

patient_col <- case_when(
  "bcr_patient_barcode" %in% names(clinical) ~ "bcr_patient_barcode",
  "submitter_id" %in% names(clinical) ~ "submitter_id",
  TRUE ~ NA_character_
)

if (is.na(patient_col)) {
  warning("No patient identifier found in clinical table. Clinical plots skipped.")
} else {
  clinical_matched <- clinical %>%
    mutate(patient_id = .data[[patient_col]]) %>%
    semi_join(metadata %>% distinct(patient_id), by = "patient_id")
  
  clinical_stage <- clinical_matched %>%
    filter(!is.na(ajcc_pathologic_stage), ajcc_pathologic_stage != "not reported") %>%
    count(ajcc_pathologic_stage, name = "n_patients") %>%
    arrange(ajcc_pathologic_stage)
  
  if (nrow(clinical_stage) > 0) {
    p_stage <- ggplot(clinical_stage, aes(x = ajcc_pathologic_stage, y = n_patients)) +
      geom_col(fill = "#59A14F", color = "grey20", width = 0.7) +
      geom_text(aes(label = n_patients), vjust = -0.35, size = 3.5) +
      labs(
        title = "AJCC pathologic stage in matched TCGA-THCA patients",
        x = "AJCC pathologic stage",
        y = "Number of patients"
      ) +
      theme_minimal(base_size = 12) +
      theme(axis.text.x = element_text(angle = 30, hjust = 1))
    
    stage_png <- file.path(project_dirs$plots, "clinical", "thca_ajcc_stage_counts.png")
    stage_pdf <- file.path(project_dirs$plots, "clinical", "thca_ajcc_stage_counts.pdf")
    
    save_plot(p_stage, stage_png, width = 7, height = 5)
    save_plot(p_stage, stage_pdf, width = 7, height = 5)
    
    add_manifest(
      "ajcc_stage_counts",
      stage_png,
      "AJCC pathologic stage distribution among matched patients."
    )
  }
  
  clinical_gender <- clinical_matched %>%
    filter(!is.na(gender), gender != "not reported") %>%
    count(gender, name = "n_patients")
  
  if (nrow(clinical_gender) > 0) {
    p_gender <- ggplot(clinical_gender, aes(x = gender, y = n_patients, fill = gender)) +
      geom_col(color = "grey20", width = 0.65) +
      geom_text(aes(label = n_patients), vjust = -0.35, size = 3.8) +
      labs(
        title = "Gender distribution in matched TCGA-THCA patients",
        x = NULL,
        y = "Number of patients"
      ) +
      theme_minimal(base_size = 12) +
      theme(legend.position = "none")
    
    gender_png <- file.path(project_dirs$plots, "clinical", "thca_gender_counts.png")
    gender_pdf <- file.path(project_dirs$plots, "clinical", "thca_gender_counts.pdf")
    
    save_plot(p_gender, gender_png, width = 5.5, height = 4.5)
    save_plot(p_gender, gender_pdf, width = 5.5, height = 4.5)
    
    add_manifest(
      "gender_counts",
      gender_png,
      "Gender distribution among matched patients."
    )
  }
  
  clinical_vital <- clinical_matched %>%
    filter(!is.na(vital_status), vital_status != "not reported") %>%
    count(vital_status, name = "n_patients")
  
  if (nrow(clinical_vital) > 0) {
    p_vital <- ggplot(clinical_vital, aes(x = vital_status, y = n_patients, fill = vital_status)) +
      geom_col(color = "grey20", width = 0.65) +
      geom_text(aes(label = n_patients), vjust = -0.35, size = 3.8) +
      labs(
        title = "Vital status in matched TCGA-THCA patients",
        x = NULL,
        y = "Number of patients"
      ) +
      theme_minimal(base_size = 12) +
      theme(legend.position = "none")
    
    vital_png <- file.path(project_dirs$plots, "clinical", "thca_vital_status_counts.png")
    vital_pdf <- file.path(project_dirs$plots, "clinical", "thca_vital_status_counts.pdf")
    
    save_plot(p_vital, vital_png, width = 5.5, height = 4.5)
    save_plot(p_vital, vital_pdf, width = 5.5, height = 4.5)
    
    add_manifest(
      "vital_status_counts",
      vital_png,
      "Vital status distribution among matched patients."
    )
  }
  
  clinical_age <- clinical_matched %>%
    mutate(age_years = as.numeric(age_at_diagnosis) / 365.25) %>%
    filter(is.finite(age_years), age_years > 0)
  
  if (nrow(clinical_age) > 0) {
    p_age <- ggplot(clinical_age, aes(x = age_years)) +
      geom_histogram(bins = 15, fill = "#F28E2B", color = "white") +
      labs(
        title = "Age at diagnosis in matched TCGA-THCA patients",
        x = "Age at diagnosis (years)",
        y = "Number of patients"
      ) +
      theme_minimal(base_size = 12)
    
    age_png <- file.path(project_dirs$plots, "clinical", "thca_age_at_diagnosis.png")
    age_pdf <- file.path(project_dirs$plots, "clinical", "thca_age_at_diagnosis.pdf")
    
    save_plot(p_age, age_png, width = 6.5, height = 4.5)
    save_plot(p_age, age_pdf, width = 6.5, height = 4.5)
    
    add_manifest(
      "age_at_diagnosis",
      age_png,
      "Age at diagnosis distribution among matched patients."
    )
  }
}



iqr_table <- read_tsv(file.path(project_dirs$tables, "thca_iqr_values.tsv"))
iqr_threshold <- as.numeric(
  state$analysis_parameters$value[state$analysis_parameters$parameter == "iqr_threshold"]
)

p_iqr <- ggplot(iqr_table, aes(x = iqr)) +
  geom_histogram(bins = 80, fill = "#4E79A7", color = "white") +
  geom_vline(xintercept = iqr_threshold, linetype = "dashed", color = "#E15759", linewidth = 0.9) +
  labs(
    title = "IQR distribution after log2 transformation",
    subtitle = paste0("10th percentile threshold = ", signif(iqr_threshold, 3)),
    x = "IQR",
    y = "Number of genes"
  ) +
  theme_minimal(base_size = 12)

iqr_png <- file.path(project_dirs$plots, "thca", "thca_iqr_distribution.png")
iqr_pdf <- file.path(project_dirs$plots, "thca", "thca_iqr_distribution.pdf")

save_plot(p_iqr, iqr_png, width = 7, height = 5)
save_plot(p_iqr, iqr_pdf, width = 7, height = 5)

add_manifest(
  "iqr_distribution",
  iqr_png,
  "Distribution of gene-wise IQR values with the percentile threshold."
)

volcano_df <- all_tested %>%
  mutate(
    neg_log10_padj = -log10(padj),
    significance = case_when(
      deg_direction == "up" ~ "Up",
      deg_direction == "down" ~ "Down",
      TRUE ~ "Not DEG"
    )
  )

top_labels <- volcano_df %>%
  filter(deg) %>%
  arrange(padj, desc(abs(logFC))) %>%
  dplyr::slice_head(n = 12)

p_volcano <- ggplot(volcano_df, aes(x = logFC, y = neg_log10_padj, color = significance)) +
  geom_point(alpha = 0.65, size = 1.2) +
  geom_vline(xintercept = c(-params$thr_logfc, params$thr_logfc), linetype = "dashed", color = "grey35") +
  geom_hline(yintercept = -log10(params$thr_padj), linetype = "dashed", color = "grey35") +
  geom_text_repel(
    data = top_labels,
    aes(label = gene_symbol),
    size = 3,
    max.overlaps = 30,
    box.padding = 0.4
  ) +
  scale_color_manual(values = c("Down" = "#4E79A7", "Not DEG" = "grey75", "Up" = "#E15759")) +
  labs(
    title = "Volcano plot of TCGA-THCA differential expression",
    x = "log2 fold-change: Tumor - Normal",
    y = "-log10(FDR)"
  ) +
  theme_minimal(base_size = 12)

volcano_png <- file.path(project_dirs$plots, "thca", "thca_volcano_final_highlighted.png")
volcano_pdf <- file.path(project_dirs$plots, "thca", "thca_volcano_final_highlighted.pdf")

save_plot(p_volcano, volcano_png, width = 8, height = 6)
save_plot(p_volcano, volcano_pdf, width = 8, height = 6)

add_manifest(
  "volcano_final_highlighted",
  volcano_png,
  "Volcano plot showing logFC and FDR, with DEG thresholds and top labels."
)

selected_gene <- params$selected_gene

if (!selected_gene %in% rownames(expr_log_filtered)) {
  selected_gene <- degs$gene_symbol[1]
}

normal_gene <- tibble(
  patient_id = normal_metadata$patient_id,
  condition = params$control_label,
  expression_log2 = as.numeric(expr_log_filtered[selected_gene, normal_metadata$sample_barcode])
)

tumor_gene <- tibble(
  patient_id = tumor_metadata$patient_id,
  condition = params$case_label,
  expression_log2 = as.numeric(expr_log_filtered[selected_gene, tumor_metadata$sample_barcode])
)

gene_box_df <- bind_rows(normal_gene, tumor_gene) %>%
  mutate(condition = factor(condition, levels = c(params$control_label, params$case_label)))

gene_stats <- all_tested %>%
  filter(gene_symbol == selected_gene) %>%
  dplyr::slice(1)

p_gene_box <- ggplot(gene_box_df, aes(x = condition, y = expression_log2, fill = condition)) +
  geom_line(aes(group = patient_id), color = "grey75", linewidth = 0.35) +
  geom_boxplot(width = 0.45, outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.08, size = 1.6, alpha = 0.75) +
  scale_fill_manual(values = c("Normal" = "#4E79A7", "Tumor" = "#E15759")) +
  labs(
    title = paste0(selected_gene, " expression in matched TCGA-THCA samples"),
    subtitle = paste0(
      "logFC = ", round(gene_stats$logFC, 3),
      ", FDR = ", signif(gene_stats$padj, 3)
    ),
    x = NULL,
    y = "log2(expression + 1)"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none")

box_png <- file.path(project_dirs$plots, "thca", paste0("thca_selected_deg_boxplot_", selected_gene, ".png"))
box_pdf <- file.path(project_dirs$plots, "thca", paste0("thca_selected_deg_boxplot_", selected_gene, ".pdf"))

save_plot(p_gene_box, box_png, width = 6, height = 5)
save_plot(p_gene_box, box_pdf, width = 6, height = 5)

add_manifest(
  "selected_deg_boxplot",
  box_png,
  paste0("Paired expression boxplot for selected DEG ", selected_gene, ".")
)

top_heatmap_genes <- degs %>%
  arrange(padj, desc(abs(logFC))) %>%
  dplyr::slice_head(n = params$heatmap_top_n) %>%
  pull(gene_symbol)

heatmap_mat <- expr_log_filtered[top_heatmap_genes, metadata$sample_barcode, drop = FALSE]

annotation_col <- metadata %>%
  select(sample_barcode, condition) %>%
  column_to_rownames("sample_barcode")

heatmap_pdf <- file.path(project_dirs$plots, "thca", "thca_deg_heatmap_top_genes.pdf")
heatmap_png <- file.path(project_dirs$plots, "thca", "thca_deg_heatmap_top_genes.png")

pheatmap(
  heatmap_mat,
  scale = "row",
  annotation_col = annotation_col,
  show_colnames = FALSE,
  fontsize_row = 6,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  filename = heatmap_pdf,
  width = 8,
  height = 10
)

pheatmap(
  heatmap_mat,
  scale = "row",
  annotation_col = annotation_col,
  show_colnames = FALSE,
  fontsize_row = 6,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  filename = heatmap_png,
  width = 8,
  height = 10
)

add_manifest(
  "top_deg_heatmap",
  heatmap_png,
  "Heatmap of top DEGs, scaled by gene."
)

run_pca <- function(mat, metadata, label, path_prefix) {
  pca <- prcomp(t(mat), center = TRUE, scale. = TRUE)
  
  variance <- tibble(
    pc = paste0("PC", seq_along(pca$sdev)),
    variance_explained = (pca$sdev^2) / sum(pca$sdev^2)
  )
  
  pca_df <- as_tibble(pca$x[, 1:2], rownames = "sample_barcode") %>%
    left_join(metadata, by = "sample_barcode")
  
  p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = condition)) +
    geom_point(size = 2.5, alpha = 0.85) +
    scale_color_manual(values = c("Normal" = "#4E79A7", "Tumor" = "#E15759")) +
    labs(
      title = paste0("PCA: ", label),
      x = paste0("PC1 (", round(100 * variance$variance_explained[1], 1), "%)"),
      y = paste0("PC2 (", round(100 * variance$variance_explained[2], 1), "%)")
    ) +
    theme_minimal(base_size = 12)
  
  png_path <- paste0(path_prefix, ".png")
  pdf_path <- paste0(path_prefix, ".pdf")
  tsv_path <- paste0(path_prefix, "_variance.tsv")
  
  save_plot(p, png_path, width = 6.5, height = 5.5)
  save_plot(p, pdf_path, width = 6.5, height = 5.5)
  write_tsv(variance, tsv_path)
  
  list(plot = p, variance = variance, png_path = png_path)
}

pca_iqr <- run_pca(
  expr_log_filtered,
  metadata,
  "IQR-filtered genes",
  file.path(project_dirs$plots, "thca", "thca_pca_iqr_filtered")
)

deg_mat <- expr_log_filtered[degs$gene_symbol, metadata$sample_barcode, drop = FALSE]

pca_degs <- run_pca(
  deg_mat,
  metadata,
  "final DEGs",
  file.path(project_dirs$plots, "thca", "thca_pca_final_degs")
)

add_manifest(
  "pca_iqr_filtered",
  pca_iqr$png_path,
  "PCA using genes retained after IQR filtering."
)

add_manifest(
  "pca_final_degs",
  pca_degs$png_path,
  "PCA using final differentially expressed genes."
)

write_tsv(plot_manifest, file.path(project_dirs$tables, "thca_plot_manifest.tsv"))

log_step(
  "03_visualize_thca completed",
  c(
    paste0("Condition plot: ", condition_png),
    paste0("IQR plot: ", iqr_png),
    paste0("Volcano plot: ", volcano_png),
    paste0("Selected gene boxplot: ", box_png),
    paste0("Heatmap: ", heatmap_png),
    paste0("PCA IQR-filtered: ", pca_iqr$png_path),
    paste0("PCA final DEGs: ", pca_degs$png_path)
  )
)

message("THCA visualizations saved in results/plots/.")
print(plot_manifest)
