source(file.path("scripts", "00_setup.R"))

log_step("09_summarize_results started")

sample_counts <- read_tsv(file.path(project_dirs$tables, "thca_analysis_sample_counts.tsv"))
gene_filter_counts <- read_tsv(file.path(project_dirs$tables, "thca_gene_filter_counts.tsv"))
deg_summary <- read_tsv(file.path(project_dirs$tables, "thca_deg_summary.tsv"))
parameters <- read_tsv(file.path(project_dirs$tables, "thca_analysis_parameters.tsv"))
degs <- read_tsv(file.path(project_dirs$tables, "thca_degs.tsv"))

go_terms <- read_tsv(file.path(project_dirs$tables, "thca_enrichr_GO_Biological_Process_2021_fdr05.tsv"))
kegg_terms <- read_tsv(file.path(project_dirs$tables, "thca_enrichr_KEGG_2021_Human_fdr05.tsv"))

mienturnet_summary <- read_tsv(file.path(project_dirs$tables, "mienturnet", "mienturnet_summary.tsv"))
mirtarbase_sig <- read_tsv(file.path(project_dirs$tables, "mienturnet", "mirtarbase_enrichment_fdr05.tsv"))

wilcox_overlap <- read_tsv(file.path(project_dirs$tables, "thca_wilcoxon_sensitivity_overlap.tsv"))
survival_cox <- read_tsv(file.path(project_dirs$tables, "thca_survival_LRP1B_cox.tsv"))
rms_manifest <- read_tsv(file.path(project_dirs$tables, "rms_extension_manifest.tsv"))
rms_pca_var <- read_tsv(file.path(project_dirs$tables, "rms_top_thca_degs_pca_variance.tsv"))

get_param <- function(name) {
  parameters$value[parameters$parameter == name][1]
}

get_count <- function(condition_name) {
  sample_counts$n_samples[sample_counts$condition == condition_name][1]
}

get_filter_count <- function(step_name) {
  gene_filter_counts$n_genes[gene_filter_counts$step == step_name][1]
}

get_deg_count <- function(direction_name) {
  deg_summary$n_genes[deg_summary$deg_direction == direction_name][1]
}

format_table <- function(df) {
  capture.output(knitr::kable(df, format = "markdown"))
}

top_degs <- degs %>%
  arrange(padj, desc(abs(logFC))) %>%
  dplyr::select(gene_symbol, logFC, padj, deg_direction) %>%
  slice_head(n = 10) %>%
  mutate(
    logFC = round(logFC, 3),
    padj = signif(padj, 3)
  )

top_go <- go_terms %>%
  arrange(adjusted_p_value) %>%
  dplyr::select(term, gene_count, adjusted_p_value) %>%
  slice_head(n = 8) %>%
  mutate(adjusted_p_value = signif(adjusted_p_value, 3))

top_kegg <- kegg_terms %>%
  arrange(adjusted_p_value) %>%
  dplyr::select(term, gene_count, adjusted_p_value) %>%
  slice_head(n = 8) %>%
  mutate(adjusted_p_value = signif(adjusted_p_value, 3))

mienturnet_small <- mienturnet_summary %>%
  dplyr::select(database, n_enrichment_results, n_fdr05, top_result, top_fdr, top_number_of_interactions) %>%
  mutate(top_fdr = signif(top_fdr, 3))

mirtarbase_small <- mirtarbase_sig %>%
  dplyr::select(micro_rna, p_value, fdr, number_of_interactions) %>%
  mutate(
    p_value = signif(p_value, 3),
    fdr = signif(fdr, 3)
  )

wilcox_small <- wilcox_overlap

survival_small <- survival_cox %>%
  mutate(
    hazard_ratio = round(hazard_ratio, 3),
    p_value = signif(p_value, 3),
    conf_low = round(conf_low, 3),
    conf_high = round(conf_high, 3)
  )

rms_small <- rms_manifest

summary_lines <- c(
  "# Results Summary",
  "",
  "This file summarizes the actual outputs generated in `project_raw`.",
  "",
  "## Main Dataset and Design",
  "",
  paste0("- Main dataset: TCGA-THCA course RNA-seq expression matrix."),
  paste0("- Clinical file: course `clinical_thca` table."),
  paste0("- Comparison: ", get_param("comparison_direction"), "."),
  paste0("- Paired analysis: ", get_param("paired_analysis"), "."),
  paste0("- Matched patients: ", get_param("n_common_patients"), "."),
  paste0("- Normal samples: ", get_count("Normal"), "."),
  paste0("- Tumor samples: ", get_count("Tumor"), "."),
  paste0("- Test used: ", get_param("test_type"), "."),
  paste0("- IQR percentile: ", get_param("iqr_percentile"), "."),
  paste0("- IQR threshold: ", get_param("iqr_threshold"), "."),
  paste0("- IQR rule: ", get_param("iqr_filter_rule"), "."),
  paste0("- DEG thresholds: abs(logFC) >= ", get_param("thr_logfc"), " and FDR <= ", get_param("thr_padj"), "."),
  "",
  "## Gene Filtering",
  "",
  paste0("- Imported gene symbols/features: ", get_filter_count("imported_gene_symbols"), "."),
  paste0("- After zero-mean filter: ", get_filter_count("after_zero_mean_filter"), "."),
  paste0("- After IQR filter: ", get_filter_count("after_iqr_filter"), "."),
  paste0("- Final DEGs: ", get_filter_count("final_degs"), "."),
  "",
  "## Differential Expression",
  "",
  paste0("- Up-regulated in tumor: ", get_deg_count("up"), "."),
  paste0("- Down-regulated in tumor: ", get_deg_count("down"), "."),
  "",
  "Top ranked DEGs:",
  "",
  format_table(top_degs),
  "",
  "Interpretation: logFC is calculated as mean Tumor minus mean Normal on the log2(expression + 1) scale. Positive logFC means higher expression in tumor; negative logFC means lower expression in tumor.",
  "",
  "## Functional Enrichment",
  "",
  paste0("- GO Biological Process significant terms: ", nrow(go_terms), "."),
  paste0("- KEGG significant pathways: ", nrow(kegg_terms), "."),
  "",
  "Top GO Biological Process terms:",
  "",
  format_table(top_go),
  "",
  "Top KEGG pathways:",
  "",
  format_table(top_kegg),
  "",
  "Interpretation: the DEG list is enriched for extracellular matrix organization, collagen/extracellular structure terms, thyroid-related processes, focal adhesion, and cancer-associated pathways.",
  "",
  "## MIENTURNET miRNA-Target Analysis",
  "",
  "- Input list: 952 DEG gene symbols.",
  "- MIENTURNET recognized 905 genes and did not recognize 47.",
  "- TargetScan is prediction-based.",
  "- miRTarBase is experimentally validated.",
  "",
  format_table(mienturnet_small),
  "",
  "Significant miRTarBase miRNAs:",
  "",
  format_table(mirtarbase_small),
  "",
  "Interpretation: TargetScan produced an exploratory predicted network but no FDR-significant families. miRTarBase identified hsa-miR-335-5p and hsa-miR-124-3p as significant validated miRNA-target enrichment results.",
  "",
  "## Robustness",
  "",
  "Paired Wilcoxon sensitivity analysis:",
  "",
  format_table(wilcox_small),
  "",
  "Interpretation: all 952 paired Student t-test DEGs were also recovered by paired Wilcoxon, with fully concordant directions.",
  "",
  "DESeq2 was not applied because the course expression matrix contains normalized decimal values rather than raw integer counts.",
  "",
  "## Survival",
  "",
  "LRP1B Cox model:",
  "",
  format_table(survival_small),
  "",
  "Interpretation: LRP1B survival analysis is exploratory. The matched subset has only 4 events, so the Cox model is underpowered and not statistically significant.",
  "",
  "## RMS Exploratory Extension",
  "",
  format_table(rms_small),
  "",
  paste0("- RMS PCA PC1 variance explained: ", round(100 * rms_pca_var$variance_explained[1], 1), "%."),
  paste0("- RMS PCA PC2 variance explained: ", round(100 * rms_pca_var$variance_explained[2], 1), "%."),
  "",
  "Interpretation: 48 of the top 50 THCA DEGs were found in GSE141690. Using these genes, RMS and normal muscle samples show strong exploratory separation, but this is not a formal validation of THCA biomarkers.",
  "",
  "## Core Takeaway",
  "",
  "The project identifies a robust differential-expression signature in matched TCGA-THCA tumor versus normal samples, links it to extracellular matrix/cancer-related biology, highlights validated miRNA candidates from miRTarBase, and adds carefully labelled robustness, survival, and RMS exploratory analyses."
)

writeLines(summary_lines, file.path(project_dirs$reports, "results_summary.md"))

log_step(
  "09_summarize_results completed",
  c(
    "Generated reports/results_summary.md",
    paste0("Final DEGs: ", get_filter_count("final_degs")),
    paste0("GO significant terms: ", nrow(go_terms)),
    paste0("KEGG significant pathways: ", nrow(kegg_terms)),
    paste0("miRTarBase significant miRNAs: ", nrow(mirtarbase_sig))
  )
)

message("Results summary generated: reports/results_summary.md")
