source(file.path("scripts", "00_setup.R"))

log_step("08_verify_outputs started")

exists_file <- function(path) {
  file.exists(path)
}

exists_pattern <- function(pattern) {
  length(Sys.glob(pattern)) > 0
}

deliverables <- tibble(
  deliverable = c(
    "Prepared THCA expression matrix",
    "THCA analysis metadata",
    "Matched TCGA patient table",
    "All tested genes table",
    "Final DEG table",
    "Gene filtering counts",
    "Analysis parameters",
    "Clinical condition plot",
    "AJCC stage plot",
    "Gender plot",
    "Vital status plot",
    "Age at diagnosis plot",
    "IQR distribution plot",
    "Volcano plot",
    "Selected DEG boxplot",
    "DEG heatmap",
    "PCA IQR-filtered",
    "PCA final DEGs",
    "GO enrichment table",
    "GO enrichment dotplot",
    "KEGG enrichment table",
    "KEGG enrichment dotplot",
    "MIENTURNET all-DEG input",
    "MIENTURNET manual protocol",
    "MIENTURNET results notes",
    "MIENTURNET summary",
    "TargetScan enrichment export",
    "miRTarBase enrichment export",
    "miRTarBase FDR-significant table",
    "Wilcoxon sensitivity all genes",
    "Wilcoxon sensitivity overlap summary",
    "Survival Cox table",
    "Survival KM plot",
    "RMS manifest",
    "RMS heatmap",
    "RMS PCA",
    "RMS selected gene boxplots",
    "Analysis log"
  ),
  path_or_pattern = c(
    file.path(project_dirs$processed, "thca_expression_analysis_matrix.tsv"),
    file.path(project_dirs$processed, "thca_sample_metadata_analysis.tsv"),
    file.path(project_dirs$processed, "thca_matched_patients.tsv"),
    file.path(project_dirs$tables, "thca_all_tested_genes.tsv"),
    file.path(project_dirs$tables, "thca_degs.tsv"),
    file.path(project_dirs$tables, "thca_gene_filter_counts.tsv"),
    file.path(project_dirs$tables, "thca_analysis_parameters.tsv"),
    file.path(project_dirs$plots, "clinical", "thca_condition_counts.png"),
    file.path(project_dirs$plots, "clinical", "thca_ajcc_stage_counts.png"),
    file.path(project_dirs$plots, "clinical", "thca_gender_counts.png"),
    file.path(project_dirs$plots, "clinical", "thca_vital_status_counts.png"),
    file.path(project_dirs$plots, "clinical", "thca_age_at_diagnosis.png"),
    file.path(project_dirs$plots, "thca", "thca_iqr_distribution.png"),
    file.path(project_dirs$plots, "thca", "thca_volcano_final_highlighted.png"),
    file.path(project_dirs$plots, "thca", "thca_selected_deg_boxplot_LRP1B.png"),
    file.path(project_dirs$plots, "thca", "thca_deg_heatmap_top_genes.png"),
    file.path(project_dirs$plots, "thca", "thca_pca_iqr_filtered.png"),
    file.path(project_dirs$plots, "thca", "thca_pca_final_degs.png"),
    file.path(project_dirs$tables, "thca_enrichr_GO_Biological_Process_2021_fdr05.tsv"),
    file.path(project_dirs$plots, "enrichment", "thca_enrichr_GO_Biological_Process_2021_dotplot.png"),
    file.path(project_dirs$tables, "thca_enrichr_KEGG_2021_Human_fdr05.tsv"),
    file.path(project_dirs$plots, "enrichment", "thca_enrichr_KEGG_2021_Human_dotplot.png"),
    file.path(project_dirs$tables, "mienturnet", "thca_degs_all_gene_symbols.txt"),
    file.path(project_dirs$reports, "mienturnet_manual_protocol.md"),
    file.path(project_dirs$reports, "mienturnet_results_notes.md"),
    file.path(project_dirs$tables, "mienturnet", "mienturnet_summary.tsv"),
    file.path(project_dirs$tables, "mienturnet", "targetscan_enrichment_all_degs.csv"),
    file.path(project_dirs$tables, "mienturnet", "mirtarbase_enrichment_all_degs.csv"),
    file.path(project_dirs$tables, "mienturnet", "mirtarbase_enrichment_fdr05.tsv"),
    file.path(project_dirs$tables, "thca_wilcoxon_sensitivity_all_genes.tsv"),
    file.path(project_dirs$tables, "thca_wilcoxon_sensitivity_overlap.tsv"),
    file.path(project_dirs$tables, "thca_survival_LRP1B_cox.tsv"),
    file.path(project_dirs$plots, "thca", "thca_survival_km_LRP1B.png"),
    file.path(project_dirs$tables, "rms_extension_manifest.tsv"),
    file.path(project_dirs$plots, "rms", "rms_top_thca_degs_heatmap.png"),
    file.path(project_dirs$plots, "rms", "rms_top_thca_degs_pca.png"),
    file.path(project_dirs$plots, "rms", "rms_selected_thca_deg_boxplots.png"),
    analysis_log_file
  ),
  required = c(
    rep(TRUE, 29),
    rep(FALSE, 9)
  )
) %>%
  mutate(
    status = if_else(
      str_detect(path_or_pattern, "\\*"),
      if_else(vapply(path_or_pattern, exists_pattern, logical(1)), "present", "missing"),
      if_else(vapply(path_or_pattern, exists_file, logical(1)), "present", "missing")
    )
  )

write_tsv(
  deliverables,
  file.path(project_dirs$tables, "project_deliverables_checklist.tsv")
)

sample_counts <- read_tsv(file.path(project_dirs$tables, "thca_analysis_sample_counts.tsv"))
deg_summary <- read_tsv(file.path(project_dirs$tables, "thca_deg_summary.tsv"))
parameters <- read_tsv(file.path(project_dirs$tables, "thca_analysis_parameters.tsv"))
mienturnet_summary <- read_tsv(file.path(project_dirs$tables, "mienturnet", "mienturnet_summary.tsv"))
wilcox_overlap <- read_tsv(file.path(project_dirs$tables, "thca_wilcoxon_sensitivity_overlap.tsv"))
rms_manifest <- read_tsv(file.path(project_dirs$tables, "rms_extension_manifest.tsv"))

missing_required <- deliverables %>%
  filter(required, status == "missing")

overall_status <- if (nrow(missing_required) == 0) {
  "All tracked required deliverables are present."
} else {
  paste0("Missing required deliverables: ", nrow(missing_required))
}

verification_lines <- c(
  "# Verification Summary",
  "",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  "",
  "## Overall Status",
  "",
  overall_status,
  "",
  "## THCA Sample Counts",
  "",
  capture.output(print(sample_counts)),
  "",
  "## THCA DEG Summary",
  "",
  capture.output(print(deg_summary)),
  "",
  "## Key Parameters",
  "",
  capture.output(print(parameters)),
  "",
  "## MIENTURNET Summary",
  "",
  capture.output(print(mienturnet_summary)),
  "",
  "## Wilcoxon Sensitivity",
  "",
  capture.output(print(wilcox_overlap)),
  "",
  "## RMS Extension",
  "",
  capture.output(print(rms_manifest)),
  "",
  "## Missing Required Deliverables",
  "",
  if (nrow(missing_required) == 0) {
    "None."
  } else {
    capture.output(print(missing_required))
  },
  "",
  "## Checklist Table",
  "",
  "See `results/tables/project_deliverables_checklist.tsv`."
)

writeLines(
  verification_lines,
  file.path(project_dirs$reports, "verification_summary.md")
)

log_step(
  "08_verify_outputs completed",
  c(
    overall_status,
    paste0("Required deliverables checked: ", sum(deliverables$required)),
    paste0("Missing required deliverables: ", nrow(missing_required))
  )
)

message(overall_status)
print(deliverables %>% count(required, status))
