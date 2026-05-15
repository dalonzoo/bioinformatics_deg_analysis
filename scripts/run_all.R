source(file.path("scripts", "00_setup.R"))

pipeline_scripts <- c(
  "01_prepare_tcga_thca.R",
  "02_de_thca_course_pipeline.R",
  "03_visualize_thca.R",
  "04_enrichment_thca.R",
  "05_mirna_mienturnet_protocol.R",
  "05b_summarize_mienturnet_exports.R",
  "06_optional_robustness.R",
  "07_rms_extension.R",
  "08_verify_outputs.R",
  "09_summarize_results.R"
)

for (script in pipeline_scripts) {
  message("\n=== Running ", script, " ===")
  source(file.path("scripts", script))
}

message("\nPipeline completed.")
message("Review reports/results_summary.md and reports/verification_summary.md.")
