source(file.path("scripts", "00_setup.R"))

suppressPackageStartupMessages({
  library(enrichR)
})

log_step("04_enrichment_thca started")

degs <- read_tsv(file.path(project_dirs$tables, "thca_degs.tsv"))

deg_genes <- degs %>%
  filter(!is.na(gene_symbol), gene_symbol != "") %>%
  pull(gene_symbol) %>%
  unique()

if (length(deg_genes) < 5) {
  stop("Too few DEG genes for enrichment.")
}

dbs <- c(
  "GO_Biological_Process_2021",
  "KEGG_2021_Human"
)

enrichr_results <- enrichR::enrichr(deg_genes, dbs)

enrichment_manifest <- tibble(
  database = character(),
  n_terms_total = integer(),
  n_terms_fdr05 = integer(),
  all_results_path = character(),
  fdr05_results_path = character(),
  dotplot_path = character(),
  barplot_path = character()
)

make_enrichment_plots <- function(enrich_df, database_name) {
  clean_db <- str_replace_all(database_name, "[^A-Za-z0-9]+", "_")
  
  enrich_clean <- enrich_df %>%
    as_tibble() %>%
    clean_names() %>%
    rename(
      term = term,
      p_value = p_value,
      adjusted_p_value = adjusted_p_value,
      odds_ratio = odds_ratio,
      combined_score = combined_score,
      genes = genes
    ) %>%
    mutate(
      gene_count = str_count(genes, ";") + 1,
      neg_log10_fdr = -log10(adjusted_p_value)
    ) %>%
    arrange(adjusted_p_value)
  
  all_path <- file.path(project_dirs$tables, paste0("thca_enrichr_", clean_db, "_all.tsv"))
  fdr_path <- file.path(project_dirs$tables, paste0("thca_enrichr_", clean_db, "_fdr05.tsv"))
  
  write_tsv(enrich_clean, all_path)
  
  enrich_fdr <- enrich_clean %>%
    filter(adjusted_p_value <= params$thr_padj)
  
  write_tsv(enrich_fdr, fdr_path)
  
  top_terms <- enrich_clean %>%
    slice_head(n = 15) %>%
    mutate(term = fct_reorder(term, neg_log10_fdr))
  
  dotplot <- ggplot(top_terms, aes(x = neg_log10_fdr, y = term, size = gene_count, color = adjusted_p_value)) +
    geom_point(alpha = 0.9) +
    scale_color_gradient(low = "#E15759", high = "#4E79A7", trans = "reverse") +
    labs(
      title = paste0("Top enriched terms: ", database_name),
      x = "-log10(FDR)",
      y = NULL,
      size = "Gene count",
      color = "FDR"
    ) +
    theme_minimal(base_size = 11)
  
  barplot <- ggplot(top_terms, aes(x = neg_log10_fdr, y = term)) +
    geom_col(fill = "#4E79A7") +
    labs(
      title = paste0("Top enriched terms: ", database_name),
      x = "-log10(FDR)",
      y = NULL
    ) +
    theme_minimal(base_size = 11)
  
  dotplot_png <- file.path(project_dirs$plots, "enrichment", paste0("thca_enrichr_", clean_db, "_dotplot.png"))
  dotplot_pdf <- file.path(project_dirs$plots, "enrichment", paste0("thca_enrichr_", clean_db, "_dotplot.pdf"))
  barplot_png <- file.path(project_dirs$plots, "enrichment", paste0("thca_enrichr_", clean_db, "_barplot.png"))
  barplot_pdf <- file.path(project_dirs$plots, "enrichment", paste0("thca_enrichr_", clean_db, "_barplot.pdf"))
  
  save_plot(dotplot, dotplot_png, width = 8.5, height = 6)
  save_plot(dotplot, dotplot_pdf, width = 8.5, height = 6)
  save_plot(barplot, barplot_png, width = 8.5, height = 6)
  save_plot(barplot, barplot_pdf, width = 8.5, height = 6)
  
  tibble(
    database = database_name,
    n_terms_total = nrow(enrich_clean),
    n_terms_fdr05 = nrow(enrich_fdr),
    all_results_path = all_path,
    fdr05_results_path = fdr_path,
    dotplot_path = dotplot_png,
    barplot_path = barplot_png
  )
}

for (db in dbs) {
  enrichment_manifest <- bind_rows(
    enrichment_manifest,
    make_enrichment_plots(enrichr_results[[db]], db)
  )
}

write_tsv(enrichment_manifest, file.path(project_dirs$tables, "thca_enrichment_manifest.tsv"))

log_step(
  "04_enrichment_thca completed",
  c(
    paste0("Input DEG genes: ", length(deg_genes)),
    paste0("Databases: ", paste(dbs, collapse = ", "))
  )
)

message("Enrichment analysis completed.")
print(enrichment_manifest)

for (db in dbs) {
  clean_db <- str_replace_all(db, "[^A-Za-z0-9]+", "_")
  top_file <- file.path(project_dirs$tables, paste0("thca_enrichr_", clean_db, "_fdr05.tsv"))
  
  message("\nTop FDR <= 0.05 terms for ", db, ":")
  top_terms <- read_tsv(top_file) %>%
    select(term, gene_count, adjusted_p_value) %>%
    slice_head(n = 8)
  
  print(top_terms)
}
