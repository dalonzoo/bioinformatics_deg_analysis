# Literature Support Template

Use this file to collect biological support for the final report and
presentation. The goal is not to cite everything, but to support the most
important claims with a few strong sources.

## How To Use

For each item, fill:

- what the paper/source supports;
- why it is relevant to this project;
- whether the source supports a strong conclusion or only biological context.

Prefer review articles for broad pathway background and primary research papers
for specific gene/miRNA claims.

## Top DEG Evidence

| Item | Project result | Literature claim to verify | Source/citation | Notes for report |
|---|---|---|---|---|
| LRP1B | Down-regulated in THCA; top DEG | Role in cancer, tumor suppression, thyroid cancer if available |  | Mention as strong DEG; avoid prognostic claim from our survival result |
| PLCH1 | Down-regulated in THCA; top DEG | Cancer or thyroid-related expression evidence |  | Use only if source is convincing |
| SAMD1 | Up-regulated in THCA; top DEG | Possible cancer/transcription/chromatin role |  | May be less central than LRP1B |
| RASSF9 | Down-regulated in THCA; top DEG | RASSF family/cancer relevance |  | Connect cautiously if RASSF9-specific evidence is limited |
| MAP3K6 | Up-regulated in THCA; top DEG | MAPK pathway/cancer signaling relevance |  | Good bridge to KEGG MAPK/cancer signaling context if supported |

## Functional Enrichment Evidence

| Item | Project result | Literature claim to verify | Source/citation | Notes for report |
|---|---|---|---|---|
| Extracellular matrix organization | Top GO term; FDR significant | ECM remodeling is involved in tumor invasion/microenvironment |  | Strong enrichment theme |
| Collagen fibril / extracellular structure | GO significant | Collagen/ECM changes in thyroid cancer or solid tumors |  | Useful for biological interpretation |
| Thyroid hormone generation | GO significant | Thyroid-specific biological signal in THCA expression data |  | Nice tissue-specific result |
| ECM-receptor interaction | KEGG significant | ECM-receptor signaling contributes to cancer progression |  | Strong KEGG result |
| Focal adhesion | KEGG significant | Focal adhesion links ECM, migration, invasion |  | Connect with motility/invasion |
| p53 signaling pathway | KEGG significant | p53 pathway involvement in cancer |  | Keep broad unless THCA-specific source found |
| Proteoglycans in cancer | KEGG significant | Proteoglycans regulate tumor microenvironment/signaling |  | Good pathway-level support |

## MIENTURNET miRNA Evidence

| Item | Project result | Literature claim to verify | Source/citation | Notes for report |
|---|---|---|---|---|
| hsa-miR-335-5p | miRTarBase significant; FDR = 1.34e-15; 213 interactions | miR-335-5p role in cancer and/or thyroid cancer |  | Main miRNA result; validated-target enrichment |
| hsa-miR-124-3p | miRTarBase significant; FDR = 1.62e-05; 112 interactions | miR-124-3p role in cancer, tumor suppression, thyroid cancer if available |  | Also appears as TargetScan top candidate, but TargetScan not FDR significant |
| TargetScan network | 0 FDR-significant families | Prediction-based miRNA-target databases are exploratory |  | Mention as candidate network only |
| miRTarBase database | 2 FDR-significant miRNAs | miRTarBase contains experimentally validated interactions |  | Supports why miRTarBase has stronger evidence |

## Robustness / Method Evidence

| Item | Project result | Literature/method claim to verify | Source/citation | Notes for report |
|---|---|---|---|---|
| Paired t-test | Main test on matched samples | Paired tests compare matched tumor-normal pairs within patient |  | Can cite statistics text or explain directly |
| FDR correction | DEG threshold uses FDR <= 0.05 | Benjamini-Hochberg controls false discovery rate |  | Important methods citation |
| Wilcoxon paired sensitivity | 952/952 overlap with t-test DEGs | Non-parametric paired test as sensitivity analysis |  | Optional method support |
| DESeq2 not used | Course matrix is normalized decimals | DESeq2 requires raw count data |  | Cite DESeq2 paper/vignette if needed |

## RMS Extension Evidence

| Item | Project result | Literature claim to verify | Source/citation | Notes for report |
|---|---|---|---|---|
| GSE141690 | 16 normal muscle, 66 RMS | Dataset description and platform |  | Cite GEO accession |
| GPL570 / RMA | Microarray log2 RMA expression | RMA-normalized microarray values are log-scale expression |  | Only needed for methods detail |
| RMS projection | 48/50 top THCA DEGs found; strong separation | Cross-context exploration, not validation |  | Be explicit about limitation |

## Final Citation Shortlist

Use this section to collect the final sources you actually cite.

| Claim | Citation | Used in report? | Used in slides? |
|---|---|---|---|
| TCGA/THCA data context |  |  |  |
| FDR / Benjamini-Hochberg |  |  |  |
| Enrichr |  |  |  |
| MIENTURNET |  |  |  |
| miRTarBase |  |  |  |
| TargetScan |  |  |  |
| ECM/cancer interpretation |  |  |  |
| miR-335-5p |  |  |  |
| miR-124-3p |  |  |  |
| GSE141690 |  |  |  |
