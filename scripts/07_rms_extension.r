source(file.path("scripts", "00_setup.R"))

suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(pheatmap)
  library(RColorBrewer)
})



log_step("07_rms_extension started")

rms_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141690/suppl/GSE141690_log2_RMA_matrix.txt.gz"
rms_raw_path <- file.path(project_dirs$raw, "GSE141690_log2_RMA_matrix.txt.gz")

if (!file.exists(rms_raw_path)) {
  download.file(rms_url, rms_raw_path, mode = "wb")
}

rms_matrix_raw <- data.table::fread(rms_raw_path, data.table = FALSE)

probe_col <- names(rms_matrix_raw)[1]

rms_expr <- rms_matrix_raw
names(rms_expr)[1] <- "probe_id"

rms_sample_cols <- setdiff(names(rms_expr), "probe_id")


rms_mat <- rms_expr %>%
  column_to_rownames("probe_id") %>%
  as.matrix()

storage.mode(rms_mat) <- "numeric"

rms_metadata <- tibble(
  sample_id = colnames(rms_mat),
  condition = case_when(
    str_detect(sample_id, "^Normal\\.") ~ "Normal muscle",
    str_detect(sample_id, "^RMS\\.") ~ "RMS",
    TRUE ~ "Other"
  )
) %>%
  filter(condition %in% c("Normal muscle", "RMS"))

rms_mat <- rms_mat[, rms_metadata$sample_id, drop = FALSE]

rms_mat <- rms_mat[, rms_metadata$sample_id, drop = FALSE]

gpl <- GEOquery::getGEO("GPL570", AnnotGPL = TRUE)
gpl_table <- GEOquery::Table(gpl) %>%
  as_tibble()

symbol_candidates <- names(gpl_table)[
  str_detect(str_to_lower(names(gpl_table)), "gene.*symbol|symbol|gene_assignment")
]

if (length(symbol_candidates) == 0) {
  message("Available GPL570 columns:")
  print(names(gpl_table))
  stop("Could not find gene symbol annotation in GPL570.")
}

symbol_col <- symbol_candidates[1]

message("GPL570 gene symbol column used: ", symbol_col)

probe_annotation <- gpl_table %>%
  transmute(
    probe_id = as.character(ID),
    gene_symbol_raw = as.character(.data[[symbol_col]])
  ) %>%
  mutate(
    gene_symbol = str_split(gene_symbol_raw, " /// ", simplify = TRUE)[, 1],
    gene_symbol = str_split(gene_symbol, " // ", simplify = TRUE)[, 1],
    gene_symbol = str_split(gene_symbol, ";", simplify = TRUE)[, 1],
    gene_symbol = str_trim(gene_symbol),
    gene_symbol = na_if(gene_symbol, ""),
    gene_symbol = na_if(gene_symbol, "---")
  ) %>%
  filter(!is.na(gene_symbol)) %>%
  distinct(probe_id, .keep_all = TRUE)

rms_expr_annotated <- rms_mat %>%
  as.data.frame(check.names = FALSE) %>%
  rownames_to_column("probe_id") %>%
  inner_join(probe_annotation %>% dplyr::select(probe_id, gene_symbol), by = "probe_id") %>%
  dplyr::select(gene_symbol, all_of(rms_metadata$sample_id))

rms_gene_expr <- rms_expr_annotated %>%
  group_by(gene_symbol) %>%
  summarise(across(where(is.numeric), \(x) mean(x, na.rm = TRUE)), .groups = "drop") %>%
  column_to_rownames("gene_symbol") %>%
  as.matrix()

degs <- read_tsv(file.path(project_dirs$tables, "thca_degs.tsv"))

top_thca_degs <- degs %>%
  arrange(padj, desc(abs(logFC))) %>%
  slice_head(n = params$heatmap_top_n)

overlap_genes <- intersect(top_thca_degs$gene_symbol, rownames(rms_gene_expr))

if (length(overlap_genes) < 5) {
  stop("Too few overlapping top THCA DEG genes found in RMS dataset.")
}

rms_overlap_mat <- rms_gene_expr[overlap_genes, rms_metadata$sample_id, drop = FALSE]

write_tsv(
  probe_annotation,
  file.path(project_dirs$processed, "rms_gse141690_gpl570_probe_annotation.tsv")
)

write_tsv(
  rms_metadata,
  file.path(project_dirs$processed, "rms_gse141690_metadata.tsv")
)

write_tsv(
  rms_overlap_mat %>%
    as.data.frame(check.names = FALSE) %>%
    rownames_to_column("gene_symbol"),
  file.path(project_dirs$processed, "rms_gse141690_top_thca_deg_expression.tsv")
)

rms_manifest <- tibble(
  item = c(
    "geo_accession",
    "platform",
    "normal_muscle_samples",
    "rms_samples",
    "top_thca_degs_requested",
    "top_thca_degs_found_in_rms",
    "interpretation"
  ),
  value = c(
    params$rms_geo_accession,
    "GPL570 Affymetrix Human Genome U133 Plus 2.0 Array",
    sum(rms_metadata$condition == "Normal muscle"),
    sum(rms_metadata$condition == "RMS"),
    nrow(top_thca_degs),
    length(overlap_genes),
    "Exploratory cross-context projection, not validation of THCA biomarkers."
  )
)

write_tsv(
  rms_manifest,
  file.path(project_dirs$tables, "rms_extension_manifest.tsv")
)

annotation_col <- rms_metadata %>%
  dplyr::select(sample_id, condition) %>%
  column_to_rownames("sample_id")

heatmap_pdf <- file.path(project_dirs$plots, "rms", "rms_top_thca_degs_heatmap.pdf")
heatmap_png <- file.path(project_dirs$plots, "rms", "rms_top_thca_degs_heatmap.png")

pheatmap(
  rms_overlap_mat,
  scale = "row",
  annotation_col = annotation_col,
  show_colnames = FALSE,
  fontsize_row = 7,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  filename = heatmap_pdf,
  width = 8,
  height = 9
)

pheatmap(
  rms_overlap_mat,
  scale = "row",
  annotation_col = annotation_col,
  show_colnames = FALSE,
  fontsize_row = 7,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  filename = heatmap_png,
  width = 8,
  height = 9
)

pca <- prcomp(t(rms_overlap_mat), center = TRUE, scale. = TRUE)

pca_variance <- tibble(
  pc = paste0("PC", seq_along(pca$sdev)),
  variance_explained = (pca$sdev^2) / sum(pca$sdev^2)
)

pca_df <- as_tibble(pca$x[, 1:2], rownames = "sample_id") %>%
  left_join(rms_metadata, by = "sample_id")

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 2.6, alpha = 0.85) +
  scale_color_manual(values = c("Normal muscle" = "#4E79A7", "RMS" = "#E15759")) +
  labs(
    title = "RMS projection using top THCA DEG overlap",
    x = paste0("PC1 (", round(100 * pca_variance$variance_explained[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * pca_variance$variance_explained[2], 1), "%)")
  ) +
  theme_minimal(base_size = 12)

pca_png <- file.path(project_dirs$plots, "rms", "rms_top_thca_degs_pca.png")
pca_pdf <- file.path(project_dirs$plots, "rms", "rms_top_thca_degs_pca.pdf")

save_plot(p_pca, pca_png, width = 6.5, height = 5.5)
save_plot(p_pca, pca_pdf, width = 6.5, height = 5.5)

write_tsv(
  pca_variance,
  file.path(project_dirs$tables, "rms_top_thca_degs_pca_variance.tsv")
)

selected_rms_genes <- overlap_genes[seq_len(min(6, length(overlap_genes)))]

box_df <- rms_gene_expr[selected_rms_genes, rms_metadata$sample_id, drop = FALSE] %>%
  as.data.frame(check.names = FALSE) %>%
  rownames_to_column("gene_symbol") %>%
  pivot_longer(
    cols = -gene_symbol,
    names_to = "sample_id",
    values_to = "expression_log2_rma"
  ) %>%
  left_join(rms_metadata, by = "sample_id")

p_box <- ggplot(box_df, aes(x = condition, y = expression_log2_rma, fill = condition)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.12, size = 1.4, alpha = 0.65) +
  facet_wrap(~ gene_symbol, scales = "free_y", ncol = 3) +
  scale_fill_manual(
    values = c("Normal muscle" = "#4E79A7", "RMS" = "#E15759"),
    name = "Condition"
  ) +
  labs(
    title = "Selected THCA DEG overlap genes in RMS dataset",
    x = NULL,
    y = "log2 RMA expression"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold")
  )


box_png <- file.path(project_dirs$plots, "rms", "rms_selected_thca_deg_boxplots.png")
box_pdf <- file.path(project_dirs$plots, "rms", "rms_selected_thca_deg_boxplots.pdf")

save_plot(p_box, box_png, width = 9, height = 6)
save_plot(p_box, box_pdf, width = 9, height = 6)

log_step(
  "07_rms_extension completed",
  c(
    paste0("Normal muscle samples: ", sum(rms_metadata$condition == "Normal muscle")),
    paste0("RMS samples: ", sum(rms_metadata$condition == "RMS")),
    paste0("Top THCA DEG overlap genes in RMS: ", length(overlap_genes)),
    paste0("Heatmap: ", heatmap_png),
    paste0("PCA: ", pca_png),
    paste0("Boxplots: ", box_png)
  )
)

message("RMS exploratory extension completed.")
print(rms_manifest)
