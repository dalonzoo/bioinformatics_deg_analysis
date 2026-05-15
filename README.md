# TCGA-THCA Differential Expression Project

This project analyzes thyroid carcinoma (TCGA-THCA) tumor samples against matched
normal thyroid tissue using the RNA-seq expression matrix and clinical table
provided for the course.

The main goal is to identify differentially expressed genes (DEGs), interpret
their biological functions, explore miRNA-target regulation with MIENTURNET, and
add clearly labelled robustness and exploratory analyses.

## Project Structure

```text
data_raw/          input files from the course and downloaded external data
data_processed/    cleaned matrices, metadata, and intermediate RDS objects
results/tables/    generated result tables
results/plots/     generated figures
reports/           summaries, protocols, verification files, and notes
scripts/           R scripts for the full workflow
presentation/      presentation material
```

## Input Data

Primary course files:

```text
data_raw/course/matrix_RNAseq_THCA.txt
data_raw/course/clinical_thca.txt
```

The expression matrix contains normalized decimal RNA-seq expression values.
For this reason, the primary pipeline uses log2-transformed expression and
paired statistical tests. DESeq2 is not applied because DESeq2 requires raw
integer count data.

## Main Analysis Design

The comparison is:

```text
Tumor relative to Normal
```

TCGA barcode sample codes are used to define groups:

```text
01 = primary tumor
11 = solid tissue normal
```

The course matrix produced:

```text
58 matched patients
58 normal samples
58 tumor samples
```

Because tumor and normal samples are matched by patient, the main test is a
paired Student t-test.

## DEG Pipeline

The core differential expression workflow is:

1. Read expression and clinical data.
2. Parse TCGA sample barcodes.
3. Keep matched Tumor/Normal patients.
4. Remove genes with mean zero in both groups.
5. Transform expression with `log2(expression + 1)`.
6. Filter genes by IQR.
7. Compute `logFC = mean(Tumor) - mean(Normal)`.
8. Run paired Student t-test.
9. Correct p-values with FDR.
10. Select DEGs with `abs(logFC) >= 1` and `FDR <= 0.05`.

The IQR threshold was the 10th percentile. In this dataset the threshold was
0, so genes were retained only if their IQR was strictly greater than the
threshold. This removes genes with no observed variability.

Main DEG result:

```text
952 final DEGs
490 up-regulated in tumor
462 down-regulated in tumor
```

## Main Results

Top ranked DEGs include:

```text
LRP1B
PLCH1
SAMD1
RASSF9
MAP3K6
CLCNKB
OCA2
STK32A
C8orf88
ABR
```

`logFC > 0` means higher expression in tumor.
`logFC < 0` means lower expression in tumor.

## Generated Figures

Clinical/cohort plots:

```text
results/plots/clinical/thca_condition_counts.png
results/plots/clinical/thca_ajcc_stage_counts.png
results/plots/clinical/thca_gender_counts.png
results/plots/clinical/thca_vital_status_counts.png
results/plots/clinical/thca_age_at_diagnosis.png
```

THCA analysis plots:

```text
results/plots/thca/thca_iqr_distribution.png
results/plots/thca/thca_volcano_final_highlighted.png
results/plots/thca/thca_selected_deg_boxplot_LRP1B.png
results/plots/thca/thca_deg_heatmap_top_genes.png
results/plots/thca/thca_pca_iqr_filtered.png
results/plots/thca/thca_pca_final_degs.png
```

The volcano plot combines effect size and FDR. The heatmap and PCA visualize
sample structure but do not replace the statistical DEG test.

## Functional Enrichment

The final DEG list was analyzed with Enrichr using:

```text
GO_Biological_Process_2021
KEGG_2021_Human
```

Results:

```text
148 significant GO Biological Process terms
10 significant KEGG pathways
```

Main biological themes include extracellular matrix organization, collagen and
extracellular structure organization, thyroid hormone generation, focal
adhesion, p53 signaling, proteoglycans in cancer, and transcriptional
misregulation in cancer.

## MIENTURNET miRNA-Target Analysis

MIENTURNET was run manually using:

```text
results/tables/mienturnet/thca_degs_all_gene_symbols.txt
```

Settings:

```text
Input type: Official Gene Symbol
Organism: Homo sapiens
Minimum miRNA-target interactions: 2
Export/display FDR threshold: 1
Interpretation threshold: FDR <= 0.05
```

MIENTURNET recognized:

```text
905 of 952 input DEG symbols
47 IDs not found
```

TargetScan:

```text
204 enrichment rows
0 miRNA families with FDR <= 0.05
```

TargetScan is interpreted as exploratory predicted network evidence.

miRTarBase:

```text
2069 enrichment rows
2 miRNAs with FDR <= 0.05
```

Significant miRTarBase results:

```text
hsa-miR-335-5p, FDR = 1.34e-15, interactions = 213
hsa-miR-124-3p, FDR = 1.62e-05, interactions = 112
```

miRTarBase is the stronger miRNA result because it is based on experimentally
validated interactions.

## Robustness and Survival

A paired Wilcoxon sensitivity analysis was run on the same matched samples.

Result:

```text
Student t-test DEGs: 952
Wilcoxon DEGs: 952
Overlap: 952
Direction concordance: 952
```

This supports the robustness of the DEG list.

LRP1B survival analysis was performed on the matched tumor subset:

```text
58 patients
4 events
hazard ratio = 2.91
p-value = 0.355
95% CI = 0.30-28.03
```

This analysis is exploratory and underpowered. It does not support a significant
prognostic conclusion.

## RMS Exploratory Extension

External dataset:

```text
GSE141690
Platform: GPL570 Affymetrix Human Genome U133 Plus 2.0 Array
16 normal muscle samples
66 RMS samples
```

The top 50 THCA DEGs were projected into the RMS dataset.

Result:

```text
48 of top 50 THCA DEGs were found in RMS
```

Using these genes, RMS and normal muscle samples showed strong exploratory
separation:

```text
PC1 variance explained: 28.4%
PC2 variance explained: 9.0%
PC1 Wilcoxon p-value: 9.04e-10
```

Hierarchical clustering with two clusters separated:

```text
Cluster 1: 16 normal muscle, 1 RMS
Cluster 2: 0 normal muscle, 65 RMS
```

This is not a formal validation of THCA biomarkers. It is an exploratory
cross-context projection.

## How To Run

Install required packages:

```r
source("scripts/install_packages.R")
```

Run the full pipeline:

```r
source("scripts/run_all.R")
```

Important note: MIENTURNET is a web-based manual step. The full automated
pipeline expects the exported MIENTURNET files to already be present in:

```text
results/plots/mienturnet/
results/tables/mienturnet/
```

The manual protocol is:

```text
reports/mienturnet_manual_protocol.md
```

The summarized MIENTURNET interpretation is:

```text
reports/mienturnet_results_notes.md
```

## Key Files

Main results:

```text
results/tables/thca_degs.tsv
results/tables/thca_all_tested_genes.tsv
results/tables/thca_gene_filter_counts.tsv
results/tables/thca_analysis_parameters.tsv
reports/results_summary.md
reports/verification_summary.md
```

MIENTURNET:

```text
results/tables/mienturnet/mienturnet_summary.tsv
results/tables/mienturnet/mirtarbase_enrichment_fdr05.tsv
reports/mienturnet_results_notes.md
```

Robustness:

```text
results/tables/thca_wilcoxon_sensitivity_overlap.tsv
results/tables/thca_survival_LRP1B_cox.tsv
```

RMS:

```text
results/tables/rms_extension_manifest.tsv
results/plots/rms/rms_top_thca_degs_pca.png
results/plots/rms/rms_top_thca_degs_heatmap.png
```

## Current Status

The analytical project is complete and internally consistent.

Remaining presentation/report tasks:

```text
complete literature support for top genes, pathways, and miRNAs
write/render final report
prepare final presentation deck
```

The core scientific story is:

```text
A robust matched TCGA-THCA tumor-vs-normal expression signature was identified,
linked to extracellular matrix and cancer-related biology, supported by a
non-parametric sensitivity check, and extended with validated miRNA-target
candidates and an exploratory RMS projection.
```
