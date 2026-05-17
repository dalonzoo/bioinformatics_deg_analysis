
## 08_verify_outputs completed
Time: 2026-05-15 17:21:55 CEST
All tracked required deliverables are present.
Required deliverables checked: 29
Missing required deliverables: 0

## 00_setup loaded
Time: 2026-05-15 17:30:06 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 09_summarize_results started
Time: 2026-05-15 17:30:06 CEST


## 09_summarize_results completed
Time: 2026-05-15 17:30:07 CEST
Generated reports/results_summary.md
Final DEGs: 952
GO significant terms: 148
KEGG significant pathways: 10
miRTarBase significant miRNAs: 2


## 00_setup loaded
Time: 2026-05-15 17:49:01 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 00_setup loaded
Time: 2026-05-15 17:49:01 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 01_prepare_tcga_thca started
Time: 2026-05-15 17:49:01 CEST


## 00_setup loaded
Time: 2026-05-15 17:50:41 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 00_setup loaded
Time: 2026-05-15 17:50:41 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 01_prepare_tcga_thca started
Time: 2026-05-15 17:50:41 CEST


## 01_prepare_tcga_thca completed
Time: 2026-05-15 17:57:16 CEST
Input rows/features: 56602
Unique gene symbols after collapsing duplicates: 55150
Total matrix samples: 568
Primary tumor / solid normal samples: 560
Matched patients: 58
Normal samples in analysis: 58
Tumor samples in analysis: 58


## 00_setup loaded
Time: 2026-05-15 17:57:16 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 02_de_thca_course_pipeline started
Time: 2026-05-15 17:57:16 CEST


## 02_de_thca_course_pipeline completed
Time: 2026-05-15 17:58:23 CEST
Imported gene symbols: 55150
After zero-mean filter: 51150
IQR threshold: 0
After IQR filter: 36212
Final DEGs: 952
Up DEGs: 490
Down DEGs: 462


## 00_setup loaded
Time: 2026-05-15 17:58:23 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 03_visualize_thca started
Time: 2026-05-15 17:58:23 CEST


## 03_visualize_thca completed
Time: 2026-05-15 17:58:35 CEST
Condition plot: results/plots/clinical/thca_condition_counts.png
IQR plot: results/plots/thca/thca_iqr_distribution.png
Volcano plot: results/plots/thca/thca_volcano_final_highlighted.png
Selected gene boxplot: results/plots/thca/thca_selected_deg_boxplot_LRP1B.png
Heatmap: results/plots/thca/thca_deg_heatmap_top_genes.png
PCA IQR-filtered: results/plots/thca/thca_pca_iqr_filtered.png
PCA final DEGs: results/plots/thca/thca_pca_final_degs.png


## 00_setup loaded
Time: 2026-05-15 17:58:36 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 04_enrichment_thca started
Time: 2026-05-15 17:58:50 CEST


## 04_enrichment_thca completed
Time: 2026-05-15 17:58:59 CEST
Input DEG genes: 952
Databases: GO_Biological_Process_2021, KEGG_2021_Human


## 00_setup loaded
Time: 2026-05-15 17:58:59 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 05_mirna_mienturnet_protocol started
Time: 2026-05-15 17:58:59 CEST


## 05_mirna_mienturnet_protocol completed
Time: 2026-05-15 17:59:00 CEST
All DEG genes: 952
Up DEG genes: 490
Down DEG genes: 462
Top100 DEG genes: 100
Genes without org.Hs.eg.db Entrez annotation: 72


## 00_setup loaded
Time: 2026-05-15 17:59:01 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 05b_summarize_mienturnet_exports started
Time: 2026-05-15 17:59:01 CEST


## 05b_summarize_mienturnet_exports completed
Time: 2026-05-15 17:59:01 CEST
TargetScan rows: 204
TargetScan FDR <= 0.05: 0
miRTarBase rows: 2069
miRTarBase FDR <= 0.05: 2


## 00_setup loaded
Time: 2026-05-15 17:59:01 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 06_optional_robustness started
Time: 2026-05-15 17:59:01 CEST


## 06_optional_robustness completed
Time: 2026-05-15 18:00:24 CEST
Student t-test DEGs: 952
Wilcoxon DEGs: 952
Overlap DEGs: 952
Survival analysis generated for LRP1B with 58 patients and 4 events.
DESeq2 skipped: normalized expression matrix, not raw counts.


## 00_setup loaded
Time: 2026-05-15 18:00:24 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 07_rms_extension started
Time: 2026-05-15 18:00:24 CEST


## 07_rms_extension completed
Time: 2026-05-15 18:00:55 CEST
Normal muscle samples: 16
RMS samples: 66
Top THCA DEG overlap genes in RMS: 48
Heatmap: results/plots/rms/rms_top_thca_degs_heatmap.png
PCA: results/plots/rms/rms_top_thca_degs_pca.png
Boxplots: results/plots/rms/rms_selected_thca_deg_boxplots.png


## 00_setup loaded
Time: 2026-05-15 18:00:55 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 08_verify_outputs started
Time: 2026-05-15 18:00:55 CEST


## 08_verify_outputs completed
Time: 2026-05-15 18:00:55 CEST
All tracked required deliverables are present.
Required deliverables checked: 29
Missing required deliverables: 0


## 00_setup loaded
Time: 2026-05-15 18:00:55 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 09_summarize_results started
Time: 2026-05-15 18:00:55 CEST


## 09_summarize_results completed
Time: 2026-05-15 18:00:55 CEST
Generated reports/results_summary.md
Final DEGs: 952
GO significant terms: 148
KEGG significant pathways: 10
miRTarBase significant miRNAs: 2


## 00_setup loaded
Time: 2026-05-17 12:58:25 CEST
Project: TCGA-THCA
Comparison: Tumor relative to Normal
DEG thresholds: abs(logFC) >= 1, FDR <= 0.05


## 01_prepare_tcga_thca started
Time: 2026-05-17 12:58:25 CEST


## 01_prepare_tcga_thca completed
Time: 2026-05-17 13:05:45 CEST
Input rows/features: 56602
Unique gene symbols after collapsing duplicates: 55150
Total matrix samples: 568
Primary tumor / solid normal samples: 560
Matched patients: 58
Normal samples in analysis: 58
Tumor samples in analysis: 58

