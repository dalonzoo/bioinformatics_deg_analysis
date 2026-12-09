# TCGA-THCA Differential Expression & Cross-Context Analysis

> **Note:** This repository contains coursework and exploratory computational research. No formal paper or publication exists for this work; refer to this repository and the accompanying presentation (`Green_Modern_Biotech_Strategy_Presentation.pdf`) for complete results.

This project analyzes thyroid carcinoma (**TCGA-THCA**) primary tumor samples (`01`) against matched solid tissue normal (`11`) using normalized RNA-seq expression data and clinical metadata. The workflow identifies differentially expressed genes (DEGs), evaluates directional biological pathway enrichment, investigates miRNA-target regulatory networks via MIENTURNET, and tests cross-context signal portability in an external rhabdomyosarcoma (**RMS**) cohort.

---

## Project Structure

```text
data_raw/          # Input course matrices and external GEO datasets
data_processed/    # Cleaned expression matrices, metadata, and intermediate RDS objects
results/tables/    # Generated DEG tables, enrichment outputs, and summary metrics
results/plots/     # Clinical, THCA differential expression, miRNA, and RMS figures
reports/           # Protocols, verification summaries, and analytical notes
scripts/           # Modular R scripts for the end-to-end analysis pipeline
presentation/      # Final presentation deck (Green_Modern_Biotech_Strategy_Presentation.pdf)
