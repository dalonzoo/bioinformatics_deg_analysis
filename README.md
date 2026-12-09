# TCGA-THCA Differential Expression & Cross-Context Analysis

> This repository contains coursework and exploratory computational research;
> no formal paper or publication exists. The final results are presented in
> the [presentation deck](presentation/Green%20Modern%20Biotech%20Strategy%20Presentation.pdf).

This project analyzes TCGA-THCA primary tumor samples (`01`) against matched
solid tissue normal samples (`11`) using normalized RNA-seq expression data and
clinical metadata. The workflow identifies differentially expressed genes
(DEGs), evaluates directional pathway enrichment, investigates miRNA-target
networks with MIENTURNET, and tests cross-context signal portability in an
external rhabdomyosarcoma (RMS) cohort.

The final presentation is available as
[Green Modern Biotech Strategy Presentation](presentation/Green%20Modern%20Biotech%20Strategy%20Presentation.pdf).

## Project Structure

```text
data_raw/          input files from the course and downloaded external data
data_processed/    cleaned matrices, metadata, and intermediate RDS objects
results/tables/    generated result tables
results/plots/     generated figures
reports/           summaries, protocols, verification files, and notes
scripts/           R scripts for the full workflow
presentation/      final presentation deck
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

Functional enrichment plots:

```text
results/plots/enrichment/thca_enrichr_directional_GO_Biological_Process_2021_comparison_dotplot.png
results/plots/enrichment/thca_enrichr_directional_KEGG_2021_Human_comparison_dotplot.png
```

MIENTURNET plots:

```text
results/plots/mienturnet/mirtarbase_interactions_barplot.png
results/plots/mienturnet/mirtarbase_top_hub_network_highlight.png
results/plots/mienturnet/mirtarbase_significant_target_genes_logfc.png
```

## Functional Enrichment

The final DEG list was analyzed with Enrichr using:

```text
GO_Biological_Process_2021
KEGG_2021_Human
```

All-DEG enrichment baseline:

```text
148 significant GO Biological Process terms
10 significant KEGG pathways
```

The same final DEG list was also split by direction and re-analyzed:

```text
Up-regulated in tumor: 490 genes
Down-regulated in tumor: 462 genes
```

Directional enrichment clarified the biology:

```text
Up GO: 79 significant terms
Up KEGG: 19 significant pathways
Down GO: 39 significant terms
Down KEGG: 1 significant pathway
```

The up-regulated tumor genes mainly drive extracellular matrix organization,
collagen/extracellular structure organization, cell adhesion, focal adhesion,
p53 signaling, and cancer-related pathway signals. The down-regulated tumor
genes retain thyroid-function-related signal, especially thyroid hormone
generation, and show much weaker KEGG enrichment.

The all-DEG enrichment is kept as a global baseline, but the directional
GO/KEGG plots are preferred for presentation because they separate tumor
remodeling signals from loss of normal thyroid-function signals.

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

The significant miRNAs map back to DEG target genes:

```text
hsa-miR-335-5p: 213 DEG targets, 112 up and 101 down
hsa-miR-124-3p: 112 DEG targets, 60 up and 52 down
Shared target genes between the two significant miRNAs: 30
```

Representative target genes by DEG rank:

```text
hsa-miR-335-5p: LRP1B, PROX1, CSGALNACT1, DLG2, ECE1, RYR2, SERINC2, CLMN, ZNF804B, MMRN1
hsa-miR-124-3p: OCA2, PAPSS2, IPCEF1, CSGALNACT1, ECE1, GDF10, GALNT7, LRIG1, CHRDL1, PLSCR4
```

miRTarBase is the stronger miRNA result because it is based on experimentally
validated interactions. These are target-enrichment results, not direct
measurements of miRNA expression.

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

To regenerate only the new directional enrichment outputs after the DEG table
already exists:

```r
source("scripts/04b_enrichment_thca_directional.R")
source("scripts/04c_plot_directional_enrichment_comparison.R")
```

The first script queries Enrichr and writes up/down GO and KEGG tables and
plots. The second script builds the presentation-friendly comparison dotplots.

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

Functional enrichment:

```text
results/tables/thca_enrichment_directional_manifest.tsv
results/tables/thca_enrichment_directional_comparison_manifest.tsv
results/tables/thca_enrichr_directional_GO_Biological_Process_2021_top_terms.tsv
results/tables/thca_enrichr_directional_KEGG_2021_Human_top_terms.tsv
results/plots/enrichment/thca_enrichr_directional_GO_Biological_Process_2021_comparison_dotplot.png
results/plots/enrichment/thca_enrichr_directional_KEGG_2021_Human_comparison_dotplot.png
```

MIENTURNET:

```text
results/tables/mienturnet/mienturnet_summary.tsv
results/tables/mienturnet/mirtarbase_enrichment_fdr05.tsv
results/tables/mienturnet/mirtarbase_significant_target_genes.tsv
results/tables/mienturnet/mirtarbase_significant_target_summary.tsv
results/plots/mienturnet/mirtarbase_significant_target_genes_logfc.png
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

The analysis and final presentation are complete. The deck summarizes the
matched TCGA-THCA comparison, directional pathway results, miRNA-target
findings, robustness and survival checks, and the exploratory RMS projection.

The core scientific story is:

```text
A robust matched TCGA-THCA tumor-vs-normal expression signature was identified,
with directional enrichment showing up-regulated tumor ECM/adhesion/cancer
signals and down-regulated thyroid-function signals. The DEG list is supported
by a non-parametric sensitivity check and extended with validated miRNA-target
candidates and an exploratory RMS projection.
```
