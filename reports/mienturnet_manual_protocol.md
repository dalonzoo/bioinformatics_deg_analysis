# MIENTURNET Manual Protocol

## Goal

Use the final TCGA-THCA DEG list to identify enriched miRNA-target relationships.

## Biological Question

Which miRNAs are predicted or experimentally supported regulators of the genes differentially expressed between thyroid tumor and matched normal tissue?

## Input Files

- `results/tables/mienturnet/thca_degs_all_gene_symbols.txt`
- `results/tables/mienturnet/thca_degs_up_gene_symbols.txt`
- `results/tables/mienturnet/thca_degs_down_gene_symbols.txt`
- `results/tables/mienturnet/thca_degs_top100_gene_symbols.txt`

Use the all-DEG list as the primary analysis.

## Web Tool Settings

- Tool: MIENTURNET
- Organism: Homo sapiens
- Input identifier: official gene symbol
- Main databases: TargetScan and miRTarBase
- Significance threshold: FDR <= 0.05

## Suggested Workflow

1. Open MIENTURNET.
2. Select Homo sapiens.
3. Upload or paste `thca_degs_all_gene_symbols.txt`.
4. Run miRNA-target enrichment using TargetScan.
5. Export enrichment table, edge list, topological properties, and network image.
6. Repeat using miRTarBase.
7. Save all exported files under `results/tables/mienturnet/` and `results/plots/mienturnet/`.

## Interpretation Notes

- TargetScan is prediction-based, so significant results suggest candidate regulatory miRNA families.
- miRTarBase is experimentally validated, so significant results are stronger evidence.
- Network images are useful for presentation, but conclusions should be based on FDR-corrected enrichment tables.
- If a database gives no FDR-significant miRNAs, describe that result as exploratory rather than negative failure.

## Files To Save After Web Analysis

- TargetScan enrichment table
- miRTarBase enrichment table
- TargetScan or miRTarBase edge list
- Network topological properties
- Network image
- Optional functional enrichment tables for selected miRNA targets
