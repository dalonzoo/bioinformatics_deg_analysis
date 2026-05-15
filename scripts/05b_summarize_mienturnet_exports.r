source(file.path("scripts", "00_setup.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(janitor)
  library(dplyr)
  library(stringr)
})

log_step("05b_summarize_mienturnet_exports started")

mienturnet_tables_dir <- file.path(project_dirs$tables, "mienturnet")
mienturnet_plots_dir <- file.path(project_dirs$plots, "mienturnet")

dir.create(mienturnet_tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(mienturnet_plots_dir, recursive = TRUE, showWarnings = FALSE)

copy_if_exists <- function(from, to) {
  if (file.exists(from)) {
    file.copy(from, to, overwrite = TRUE)
    TRUE
  } else {
    warning("Missing file: ", from)
    FALSE
  }
}

copy_if_exists(
  file.path(mienturnet_plots_dir, "Mienturnet Enrichment results TargetScan.csv"),
  file.path(mienturnet_tables_dir, "targetscan_enrichment_all_degs.csv")
)

copy_if_exists(
  file.path(mienturnet_plots_dir, "Mienturnet Enrichment results miRTarBase.csv"),
  file.path(mienturnet_tables_dir, "mirtarbase_enrichment_all_degs.csv")
)

copy_if_exists(
  file.path(mienturnet_plots_dir, "miRNA-target TargetScan.csv"),
  file.path(mienturnet_tables_dir, "mienturnet_edge_list_targetscan.csv")
)

copy_if_exists(
  file.path(mienturnet_plots_dir, "miRNA-target miRTarBase.csv"),
  file.path(mienturnet_tables_dir, "mienturnet_edge_list_mirtarbase.csv")
)

copy_if_exists(
  file.path(mienturnet_plots_dir, "miRNA-target TargetScan_network_properties.csv"),
  file.path(mienturnet_tables_dir, "targetscan_network_topological_properties.csv")
)

copy_if_exists(
  file.path(mienturnet_plots_dir, "miRNA-target miRTarBase_network_properties.csv"),
  file.path(mienturnet_tables_dir, "mirtarbase_network_topological_properties.csv")
)

targetscan_path <- file.path(mienturnet_tables_dir, "targetscan_enrichment_all_degs.csv")
mirtarbase_path <- file.path(mienturnet_tables_dir, "mirtarbase_enrichment_all_degs.csv")

targetscan <- fread(targetscan_path, data.table = FALSE) %>%
  clean_names()

mirtarbase <- fread(mirtarbase_path, data.table = FALSE) %>%
  clean_names()

targetscan_top <- targetscan %>%
  arrange(fdr) %>%
  dplyr::select(seed, mi_rna_family, p_value, fdr, odd_ratio, number_of_interactions) %>%
  slice_head(n = 10)

mirtarbase_top <- mirtarbase %>%
  arrange(fdr) %>%
  dplyr::select(micro_rna, p_value, fdr, odd_ratio, number_of_interactions) %>%
  slice_head(n = 10)

targetscan_fdr05 <- targetscan %>%
  filter(fdr <= params$thr_padj)

mirtarbase_fdr05 <- mirtarbase %>%
  filter(fdr <= params$thr_padj)

write_tsv(targetscan_top, file.path(mienturnet_tables_dir, "targetscan_top10_enrichment.tsv"))
write_tsv(mirtarbase_top, file.path(mienturnet_tables_dir, "mirtarbase_top10_enrichment.tsv"))
write_tsv(targetscan_fdr05, file.path(mienturnet_tables_dir, "targetscan_enrichment_fdr05.tsv"))
write_tsv(mirtarbase_fdr05, file.path(mienturnet_tables_dir, "mirtarbase_enrichment_fdr05.tsv"))

summary <- tibble(
  database = c("TargetScan", "miRTarBase"),
  evidence_type = c("Predicted miRNA-target interactions", "Experimentally validated miRNA-target interactions"),
  input_degs = c(952, 952),
  ids_found_by_mienturnet = c(905, 905),
  ids_not_found_by_mienturnet = c(47, 47),
  n_enrichment_results = c(nrow(targetscan), nrow(mirtarbase)),
  n_fdr05 = c(nrow(targetscan_fdr05), nrow(mirtarbase_fdr05)),
  top_result = c(targetscan_top$mi_rna_family[1], mirtarbase_top$micro_rna[1]),
  top_p_value = c(targetscan_top$p_value[1], mirtarbase_top$p_value[1]),
  top_fdr = c(targetscan_top$fdr[1], mirtarbase_top$fdr[1]),
  top_number_of_interactions = c(
    targetscan_top$number_of_interactions[1],
    mirtarbase_top$number_of_interactions[1]
  ),
  interpretation = c(
    "No TargetScan miRNA family passed FDR <= 0.05; interpret as exploratory predicted network.",
    "miRTarBase identified FDR-significant validated miRNAs; strongest evidence for miRNA-target regulation."
  )
)

write_tsv(summary, file.path(mienturnet_tables_dir, "mienturnet_summary.tsv"))

notes <- c(
  "# MIENTURNET Results Notes",
  "",
  "## Input",
  "",
  "- Input list: final TCGA-THCA DEG gene symbols.",
  "- Total input DEGs: 952.",
  "- IDs found by MIENTURNET: 905.",
  "- IDs not found by MIENTURNET: 47.",
  "- Organism: Homo sapiens.",
  "- Input type: Official Gene Symbol.",
  "- Minimum miRNA-target interactions: 2.",
  "- Web display/export FDR threshold: 1, used to export complete tables.",
  "- Interpretation threshold: FDR <= 0.05.",
  "",
  "## TargetScan",
  "",
  paste0("- Enrichment rows: ", nrow(targetscan), "."),
  paste0("- FDR <= 0.05 rows: ", nrow(targetscan_fdr05), "."),
  paste0("- Top family by FDR: ", targetscan_top$mi_rna_family[1], "."),
  paste0("- Top p-value: ", signif(targetscan_top$p_value[1], 3), "."),
  paste0("- Top FDR: ", signif(targetscan_top$fdr[1], 3), "."),
  paste0("- Number of interactions for top family: ", targetscan_top$number_of_interactions[1], "."),
  "",
  "Interpretation: TargetScan is prediction-based. In this run, no miRNA family passed FDR <= 0.05, so TargetScan should be presented as exploratory network evidence rather than a statistically significant enrichment result.",
  "",
  "## miRTarBase",
  "",
  paste0("- Enrichment rows: ", nrow(mirtarbase), "."),
  paste0("- FDR <= 0.05 rows: ", nrow(mirtarbase_fdr05), "."),
  paste0("- Top miRNA by FDR: ", mirtarbase_top$micro_rna[1], "."),
  paste0("- Top p-value: ", signif(mirtarbase_top$p_value[1], 3), "."),
  paste0("- Top FDR: ", signif(mirtarbase_top$fdr[1], 3), "."),
  paste0("- Number of interactions for top miRNA: ", mirtarbase_top$number_of_interactions[1], "."),
  "",
  "Significant miRTarBase miRNAs:",
  paste0(
    "- ", mirtarbase_fdr05$micro_rna,
    ": FDR = ", signif(mirtarbase_fdr05$fdr, 3),
    ", interactions = ", mirtarbase_fdr05$number_of_interactions
  ),
  "",
  "Interpretation: miRTarBase contains experimentally validated interactions. Therefore, hsa-miR-335-5p and hsa-miR-124-3p represent the strongest miRNA-target findings in this project.",
  "",
  "## Reporting Rule",
  "",
  "Use TargetScan as exploratory/predicted network context. Use miRTarBase FDR-significant miRNAs as the main miRNA-target enrichment result."
)

writeLines(notes, file.path(project_dirs$reports, "mienturnet_results_notes.md"))

log_step(
  "05b_summarize_mienturnet_exports completed",
  c(
    paste0("TargetScan rows: ", nrow(targetscan)),
    paste0("TargetScan FDR <= 0.05: ", nrow(targetscan_fdr05)),
    paste0("miRTarBase rows: ", nrow(mirtarbase)),
    paste0("miRTarBase FDR <= 0.05: ", nrow(mirtarbase_fdr05))
  )
)

message("MIENTURNET exports summarized.")
print(summary)
print(mirtarbase_fdr05 %>% dplyr::select(micro_rna, p_value, fdr, number_of_interactions))
