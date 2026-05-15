# MIENTURNET Results Notes

## Input

- Input list: final TCGA-THCA DEG gene symbols.
- Total input DEGs: 952.
- IDs found by MIENTURNET: 905.
- IDs not found by MIENTURNET: 47.
- Organism: Homo sapiens.
- Input type: Official Gene Symbol.
- Minimum miRNA-target interactions: 2.
- Web display/export FDR threshold: 1, used to export complete tables.
- Interpretation threshold: FDR <= 0.05.

## TargetScan

- Enrichment rows: 204.
- FDR <= 0.05 rows: 0.
- Top family by FDR: hsa-miR-124-3p.1.
- Top p-value: 0.00798.
- Top FDR: 0.666.
- Number of interactions for top family: 108.

Interpretation: TargetScan is prediction-based. In this run, no miRNA family passed FDR <= 0.05, so TargetScan should be presented as exploratory network evidence rather than a statistically significant enrichment result.

## miRTarBase

- Enrichment rows: 2069.
- FDR <= 0.05 rows: 2.
- Top miRNA by FDR: hsa-miR-335-5p.
- Top p-value: 5.66e-19.
- Top FDR: 1.34e-15.
- Number of interactions for top miRNA: 213.

Significant miRTarBase miRNAs:
- hsa-miR-335-5p: FDR = 1.34e-15, interactions = 213
- hsa-miR-124-3p: FDR = 1.62e-05, interactions = 112

Interpretation: miRTarBase contains experimentally validated interactions. Therefore, hsa-miR-335-5p and hsa-miR-124-3p represent the strongest miRNA-target findings in this project.

## Reporting Rule

Use TargetScan as exploratory/predicted network context. Use miRTarBase FDR-significant miRNAs as the main miRNA-target enrichment result.
