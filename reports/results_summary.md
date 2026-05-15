# Results Summary

This file summarizes the actual outputs generated in `project_raw`.

## Main Dataset and Design

- Main dataset: TCGA-THCA course RNA-seq expression matrix.
- Clinical file: course `clinical_thca` table.
- Comparison: Tumor relative to normal.
- Paired analysis: TRUE.
- Matched patients: 58.
- Normal samples: 58.
- Tumor samples: 58.
- Test used: paired Student t-test on matched tumor-normal patients.
- IQR percentile: 0.1.
- IQR threshold: 0.
- IQR rule: keep genes with IQR strictly greater than the percentile threshold.
- DEG thresholds: abs(logFC) >= 1 and FDR <= 0.05.

## Gene Filtering

- Imported gene symbols/features: 55150.
- After zero-mean filter: 51150.
- After IQR filter: 36212.
- Final DEGs: 952.

## Differential Expression

- Up-regulated in tumor: 490.
- Down-regulated in tumor: 462.

Top ranked DEGs:



|gene_symbol |  logFC| padj|deg_direction |
|:-----------|------:|----:|:-------------|
|LRP1B       | -1.573|    0|down          |
|PLCH1       | -1.618|    0|down          |
|SAMD1       |  1.084|    0|up            |
|RASSF9      | -1.402|    0|down          |
|MAP3K6      |  1.104|    0|up            |
|CLCNKB      | -2.055|    0|down          |
|OCA2        | -1.912|    0|down          |
|STK32A      |  1.867|    0|up            |
|C8orf88     | -1.677|    0|down          |
|ABR         |  1.125|    0|up            |

Interpretation: logFC is calculated as mean Tumor minus mean Normal on the log2(expression + 1) scale. Positive logFC means higher expression in tumor; negative logFC means lower expression in tumor.

## Functional Enrichment

- GO Biological Process significant terms: 148.
- KEGG significant pathways: 10.

Top GO Biological Process terms:



|term                                                            | gene_count| adjusted_p_value|
|:---------------------------------------------------------------|----------:|----------------:|
|extracellular matrix organization (GO:0030198)                  |         46|         0.00e+00|
|extracellular structure organization (GO:0043062)               |         32|         1.99e-05|
|external encapsulating structure organization (GO:0045229)      |         31|         5.31e-05|
|thyroid hormone generation (GO:0006590)                         |          7|         3.11e-04|
|collagen fibril organization (GO:0030199)                       |         17|         6.11e-04|
|regulation of type B pancreatic cell proliferation (GO:0061469) |          5|         8.30e-04|
|supramolecular fiber organization (GO:0097435)                  |         38|         1.03e-03|
|positive regulation of cell motility (GO:2000147)               |         28|         1.03e-03|

Top KEGG pathways:



|term                                    | gene_count| adjusted_p_value|
|:---------------------------------------|----------:|----------------:|
|ECM-receptor interaction                |         17|         0.000195|
|Small cell lung cancer                  |         17|         0.000195|
|Transcriptional misregulation in cancer |         22|         0.010200|
|p53 signaling pathway                   |         12|         0.010200|
|Complement and coagulation cascades     |         13|         0.010200|
|Focal adhesion                          |         22|         0.011400|
|Proteoglycans in cancer                 |         22|         0.013000|
|Mineral absorption                      |         10|         0.015600|

Interpretation: the DEG list is enriched for extracellular matrix organization, collagen/extracellular structure terms, thyroid-related processes, focal adhesion, and cancer-associated pathways.

## MIENTURNET miRNA-Target Analysis

- Input list: 952 DEG gene symbols.
- MIENTURNET recognized 905 genes and did not recognize 47.
- TargetScan is prediction-based.
- miRTarBase is experimentally validated.



|database   | n_enrichment_results| n_fdr05|top_result       | top_fdr| top_number_of_interactions|
|:----------|--------------------:|-------:|:----------------|-------:|--------------------------:|
|TargetScan |                  204|       0|hsa-miR-124-3p.1 |   0.666|                        108|
|miRTarBase |                 2069|       2|hsa-miR-335-5p   |   0.000|                        213|

Significant miRTarBase miRNAs:



|micro_rna      | p_value|      fdr| number_of_interactions|
|:--------------|-------:|--------:|----------------------:|
|hsa-miR-335-5p |       0| 0.00e+00|                    213|
|hsa-miR-124-3p |       0| 1.62e-05|                    112|

Interpretation: TargetScan produced an exploratory predicted network but no FDR-significant families. miRTarBase identified hsa-miR-335-5p and hsa-miR-124-3p as significant validated miRNA-target enrichment results.

## Robustness

Paired Wilcoxon sensitivity analysis:



|metric                          | value|
|:-------------------------------|-----:|
|student_t_degs                  |   952|
|wilcoxon_degs                   |   952|
|overlap_degs                    |   952|
|student_t_only                  |     0|
|wilcoxon_only                   |     0|
|direction_concordant_in_overlap |   952|

Interpretation: all 952 paired Student t-test DEGs were also recovered by paired Wilcoxon, with fully concordant directions.

DESeq2 was not applied because the course expression matrix contains normalized decimal values rather than raw integer counts.

## Survival

LRP1B Cox model:



|gene_symbol | n_patients| n_events|comparison             | hazard_ratio| p_value| conf_low| conf_high|
|:-----------|----------:|--------:|:----------------------|------------:|-------:|--------:|---------:|
|LRP1B       |         58|        4|High vs Low expression |        2.911|   0.355|    0.302|     28.03|

Interpretation: LRP1B survival analysis is exploratory. The matched subset has only 4 events, so the Cox model is underpowered and not statistically significant.

## RMS Exploratory Extension



|item                       |value                                                                    |
|:--------------------------|:------------------------------------------------------------------------|
|geo_accession              |GSE141690                                                                |
|platform                   |GPL570 Affymetrix Human Genome U133 Plus 2.0 Array                       |
|normal_muscle_samples      |16                                                                       |
|rms_samples                |66                                                                       |
|top_thca_degs_requested    |50                                                                       |
|top_thca_degs_found_in_rms |48                                                                       |
|interpretation             |Exploratory cross-context projection, not validation of THCA biomarkers. |

- RMS PCA PC1 variance explained: 28.4%.
- RMS PCA PC2 variance explained: 9%.

Interpretation: 48 of the top 50 THCA DEGs were found in GSE141690. Using these genes, RMS and normal muscle samples show strong exploratory separation, but this is not a formal validation of THCA biomarkers.

## Core Takeaway

The project identifies a robust differential-expression signature in matched TCGA-THCA tumor versus normal samples, links it to extracellular matrix/cancer-related biology, highlights validated miRNA candidates from miRTarBase, and adds carefully labelled robustness, survival, and RMS exploratory analyses.
