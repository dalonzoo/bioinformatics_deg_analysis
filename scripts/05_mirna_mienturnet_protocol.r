source(file.path("scripts", "00_setup.R"))

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

log_step("05_mirna_mienturnet_protocol started")

degs <- read_tsv(file.path(project_dirs$tables, "thca_degs.tsv"))

mienturnet_dir <- file.path(project_dirs$tables, "mienturnet")
dir.create(mienturnet_dir, recursive = TRUE, showWarnings = FALSE)

deg_all <- degs %>%
  filter(!is.na(gene_symbol), gene_symbol != "") %>%
  arrange(padj, desc(abs(logFC)))

deg_up <- deg_all %>%
  filter(deg_direction == "up")

deg_down <- deg_all %>%
  filter(deg_direction == "down")

deg_top100 <- deg_all %>%
  slice_head(n = 100)

writeLines(deg_all$gene_symbol, file.path(mienturnet_dir, "thca_degs_all_gene_symbols.txt"))
writeLines(deg_up$gene_symbol, file.path(mienturnet_dir, "thca_degs_up_gene_symbols.txt"))
writeLines(deg_down$gene_symbol, file.path(mienturnet_dir, "thca_degs_down_gene_symbols.txt"))
writeLines(deg_top100$gene_symbol, file.path(mienturnet_dir, "thca_degs_top100_gene_symbols.txt"))

deg_symbols <- unique(deg_all$gene_symbol)

entrez_map <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = deg_symbols,
  keytype = "SYMBOL",
  column = "ENTREZID",
  multiVals = "first"
)

gene_name_map <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = deg_symbols,
  keytype = "SYMBOL",
  column = "GENENAME",
  multiVals = "first"
)

annotation <- tibble(
  gene_symbol = names(entrez_map),
  entrez_id = unname(entrez_map),
  gene_name = unname(gene_name_map)
)

deg_annotation <- deg_all %>%
  left_join(annotation, by = "gene_symbol") %>%
  mutate(
    has_entrez_annotation = !is.na(entrez_id)
  )

write_tsv(
  deg_annotation,
  file.path(mienturnet_dir, "mienturnet_input_list_annotation_all_degs.csv")
)

unrecognized <- deg_annotation %>%
  filter(!has_entrez_annotation) %>%
  dplyr::select(gene_symbol, logFC, padj, deg_direction)


write_tsv(
  unrecognized,
  file.path(mienturnet_dir, "mienturnet_unrecognized_ids.tsv")
)

input_summary <- tibble(
  input_list = c("all_degs", "up_degs", "down_degs", "top100_degs", "unrecognized_by_org_hs_eg_db"),
  n_genes = c(
    nrow(deg_all),
    nrow(deg_up),
    nrow(deg_down),
    nrow(deg_top100),
    nrow(unrecognized)
  ),
  file = c(
    file.path(mienturnet_dir, "thca_degs_all_gene_symbols.txt"),
    file.path(mienturnet_dir, "thca_degs_up_gene_symbols.txt"),
    file.path(mienturnet_dir, "thca_degs_down_gene_symbols.txt"),
    file.path(mienturnet_dir, "thca_degs_top100_gene_symbols.txt"),
    file.path(mienturnet_dir, "mienturnet_unrecognized_ids.tsv")
  )
)

write_tsv(
  input_summary,
  file.path(mienturnet_dir, "mienturnet_input_summary.tsv")
)

run_parameters <- tibble(
  parameter = c(
    "tool",
    "organism",
    "input_id_type",
    "recommended_primary_input",
    "alternative_inputs",
    "main_databases_to_try",
    "statistical_threshold",
    "interpretation_rule"
  ),
  value = c(
    "MIENTURNET web server",
    "Homo sapiens",
    "Official gene symbol",
    "results/tables/mienturnet/thca_degs_all_gene_symbols.txt",
    "up DEG, down DEG, top100 DEG",
    "TargetScan and miRTarBase",
    "FDR <= 0.05",
    "Treat FDR-significant miRNAs as stronger evidence; non-significant networks are exploratory."
  )
)

write_tsv(
  run_parameters,
  file.path(mienturnet_dir, "mienturnet_run_parameters.tsv")
)

protocol_lines <- c(
  "# MIENTURNET Manual Protocol",
  "",
  "## Goal",
  "",
  "Use the final TCGA-THCA DEG list to identify enriched miRNA-target relationships.",
  "",
  "## Biological Question",
  "",
  "Which miRNAs are predicted or experimentally supported regulators of the genes differentially expressed between thyroid tumor and matched normal tissue?",
  "",
  "## Input Files",
  "",
  "- `results/tables/mienturnet/thca_degs_all_gene_symbols.txt`",
  "- `results/tables/mienturnet/thca_degs_up_gene_symbols.txt`",
  "- `results/tables/mienturnet/thca_degs_down_gene_symbols.txt`",
  "- `results/tables/mienturnet/thca_degs_top100_gene_symbols.txt`",
  "",
  "Use the all-DEG list as the primary analysis.",
  "",
  "## Web Tool Settings",
  "",
  "- Tool: MIENTURNET",
  "- Organism: Homo sapiens",
  "- Input identifier: official gene symbol",
  "- Main databases: TargetScan and miRTarBase",
  "- Significance threshold: FDR <= 0.05",
  "",
  "## Suggested Workflow",
  "",
  "1. Open MIENTURNET.",
  "2. Select Homo sapiens.",
  "3. Upload or paste `thca_degs_all_gene_symbols.txt`.",
  "4. Run miRNA-target enrichment using TargetScan.",
  "5. Export enrichment table, edge list, topological properties, and network image.",
  "6. Repeat using miRTarBase.",
  "7. Save all exported files under `results/tables/mienturnet/` and `results/plots/mienturnet/`.",
  "",
  "## Interpretation Notes",
  "",
  "- TargetScan is prediction-based, so significant results suggest candidate regulatory miRNA families.",
  "- miRTarBase is experimentally validated, so significant results are stronger evidence.",
  "- Network images are useful for presentation, but conclusions should be based on FDR-corrected enrichment tables.",
  "- If a database gives no FDR-significant miRNAs, describe that result as exploratory rather than negative failure.",
  "",
  "## Files To Save After Web Analysis",
  "",
  "- TargetScan enrichment table",
  "- miRTarBase enrichment table",
  "- TargetScan or miRTarBase edge list",
  "- Network topological properties",
  "- Network image",
  "- Optional functional enrichment tables for selected miRNA targets"
)

writeLines(protocol_lines, file.path(project_dirs$reports, "mienturnet_manual_protocol.md"))

log_step(
  "05_mirna_mienturnet_protocol completed",
  c(
    paste0("All DEG genes: ", nrow(deg_all)),
    paste0("Up DEG genes: ", nrow(deg_up)),
    paste0("Down DEG genes: ", nrow(deg_down)),
    paste0("Top100 DEG genes: ", nrow(deg_top100)),
    paste0("Genes without org.Hs.eg.db Entrez annotation: ", nrow(unrecognized))
  )
)

message("MIENTURNET input files and protocol generated.")
print(input_summary)
