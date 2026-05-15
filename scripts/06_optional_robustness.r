source(file.path("scripts", "00_setup.R"))

suppressPackageStartupMessages({
  library(survival)
  library(survminer)
})

log_step("06_optional_robustness started")

state <- readRDS(file.path(project_dirs$processed, "thca_analysis_state.rds"))

expr_log_filtered <- state$expr_log_filtered
metadata <- state$metadata
normal_metadata <- state$normal_metadata
tumor_metadata <- state$tumor_metadata
all_tested <- state$all_tested
degs <- state$degs

safe_paired_wilcox <- function(case_values, control_values) {
  keep <- is.finite(case_values) & is.finite(control_values)
  case_values <- case_values[keep]
  control_values <- control_values[keep]
  
  if (length(case_values) < 3) {
    return(NA_real_)
  }
  
  differences <- case_values - control_values
  
  if (all(differences == 0)) {
    return(NA_real_)
  }
  
  suppressWarnings(
    wilcox.test(case_values, control_values, paired = TRUE, exact = FALSE)$p.value
  )
}

wilcox_pvalue <- vapply(
  rownames(expr_log_filtered),
  function(gene) {
    safe_paired_wilcox(
      case_values = expr_log_filtered[gene, tumor_metadata$sample_barcode],
      control_values = expr_log_filtered[gene, normal_metadata$sample_barcode]
    )
  },
  numeric(1)
)

wilcox_results <- all_tested %>%
  dplyr::select(gene_symbol, logFC, deg, deg_direction, pvalue, padj) %>%
  mutate(
    wilcox_pvalue = wilcox_pvalue[gene_symbol],
    wilcox_padj = p.adjust(wilcox_pvalue, method = "fdr"),
    wilcox_deg = !is.na(wilcox_padj) &
      abs(logFC) >= params$thr_logfc &
      wilcox_padj <= params$thr_padj,
    wilcox_direction = case_when(
      wilcox_deg & logFC > 0 ~ "up",
      wilcox_deg & logFC < 0 ~ "down",
      TRUE ~ "not_deg"
    )
  )

wilcox_degs <- wilcox_results %>%
  filter(wilcox_deg)

overlap_summary <- tibble(
  metric = c(
    "student_t_degs",
    "wilcoxon_degs",
    "overlap_degs",
    "student_t_only",
    "wilcoxon_only",
    "direction_concordant_in_overlap"
  ),
  value = c(
    nrow(degs),
    nrow(wilcox_degs),
    length(intersect(degs$gene_symbol, wilcox_degs$gene_symbol)),
    length(setdiff(degs$gene_symbol, wilcox_degs$gene_symbol)),
    length(setdiff(wilcox_degs$gene_symbol, degs$gene_symbol)),
    wilcox_results %>%
      filter(deg, wilcox_deg) %>%
      summarise(n = sum(deg_direction == wilcox_direction, na.rm = TRUE)) %>%
      pull(n)
  )
)

write_tsv(
  wilcox_results,
  file.path(project_dirs$tables, "thca_wilcoxon_sensitivity_all_genes.tsv")
)

write_tsv(
  wilcox_degs,
  file.path(project_dirs$tables, "thca_wilcoxon_sensitivity_degs.tsv")
)

write_tsv(
  overlap_summary,
  file.path(project_dirs$tables, "thca_wilcoxon_sensitivity_overlap.tsv")
)

selected_gene <- params$selected_gene

clinical <- read_tsv(file.path(project_dirs$processed, "thca_clinical_raw.tsv"))

patient_col <- case_when(
  "bcr_patient_barcode" %in% names(clinical) ~ "bcr_patient_barcode",
  "submitter_id" %in% names(clinical) ~ "submitter_id",
  TRUE ~ NA_character_
)

survival_done <- FALSE
survival_note <- "Survival analysis skipped."

if (!is.na(patient_col) && selected_gene %in% rownames(expr_log_filtered)) {
  tumor_expr <- tibble(
    patient_id = tumor_metadata$patient_id,
    expression_log2 = as.numeric(expr_log_filtered[selected_gene, tumor_metadata$sample_barcode])
  )
  
  survival_data <- clinical %>%
    mutate(patient_id = substr(as.character(.data[[patient_col]]), 1, 12)) %>%
    inner_join(tumor_expr, by = "patient_id") %>%
    mutate(
      days_to_death_num = suppressWarnings(as.numeric(days_to_death)),
      days_to_last_follow_up_num = suppressWarnings(as.numeric(days_to_last_follow_up)),
      follow_up_days = case_when(
        !is.na(days_to_death_num) ~ days_to_death_num,
        !is.na(days_to_last_follow_up_num) ~ days_to_last_follow_up_num,
        TRUE ~ NA_real_
      ),
      event = case_when(
        str_to_lower(vital_status) == "dead" ~ 1,
        str_to_lower(vital_status) == "alive" ~ 0,
        TRUE ~ NA_real_
      )
    ) %>%
    filter(
      is.finite(follow_up_days),
      follow_up_days > 0,
      !is.na(event),
      is.finite(expression_log2)
    ) %>%
    mutate(
      expression_group = if_else(
        expression_log2 >= median(expression_log2, na.rm = TRUE),
        "High",
        "Low"
      ),
      expression_group = factor(expression_group, levels = c("Low", "High"))
    )
  
  write_tsv(
    survival_data,
    file.path(project_dirs$tables, paste0("thca_survival_", selected_gene, "_data.tsv"))
  )
  
  if (nrow(survival_data) >= 10 && sum(survival_data$event == 1) >= 3) {
    surv_object <- Surv(time = survival_data$follow_up_days, event = survival_data$event)
    fit <- survfit(surv_object ~ expression_group, data = survival_data)
    cox_fit <- coxph(surv_object ~ expression_group, data = survival_data)
    
    cox_summary <- summary(cox_fit)
    
    cox_table <- tibble(
      gene_symbol = selected_gene,
      n_patients = nrow(survival_data),
      n_events = sum(survival_data$event == 1),
      comparison = "High vs Low expression",
      hazard_ratio = unname(cox_summary$coefficients[1, "exp(coef)"]),
      p_value = unname(cox_summary$coefficients[1, "Pr(>|z|)"]),
      conf_low = unname(cox_summary$conf.int[1, "lower .95"]),
      conf_high = unname(cox_summary$conf.int[1, "upper .95"])
    )
    
    write_tsv(
      cox_table,
      file.path(project_dirs$tables, paste0("thca_survival_", selected_gene, "_cox.tsv"))
    )
    
    km_plot <- ggsurvplot(
      fit,
      data = survival_data,
      risk.table = TRUE,
      pval = TRUE,
      conf.int = FALSE,
      palette = c("#4E79A7", "#E15759"),
      title = paste0("Kaplan-Meier survival by ", selected_gene, " expression"),
      xlab = "Days",
      ylab = "Overall survival probability"
    )
    
    km_png <- file.path(project_dirs$plots, "thca", paste0("thca_survival_km_", selected_gene, ".png"))
    km_pdf <- file.path(project_dirs$plots, "thca", paste0("thca_survival_km_", selected_gene, ".pdf"))
    
    ggsave(km_png, km_plot$plot, width = 7, height = 5, dpi = 300)
    ggsave(km_pdf, km_plot$plot, width = 7, height = 5)
    
    survival_done <- TRUE
    survival_note <- paste0(
      "Survival analysis generated for ", selected_gene,
      " with ", nrow(survival_data),
      " patients and ", sum(survival_data$event == 1), " events."
    )
  } else {
    survival_note <- paste0(
      "Survival data available for ", nrow(survival_data),
      " matched tumor patients, with ", sum(survival_data$event == 1),
      " events. Kaplan-Meier/Cox not run because the matched subset is underpowered."
    )
  }
}

method_notes <- tibble(
  topic = c(
    "DESeq2",
    "Wilcoxon paired sensitivity",
    "Survival analysis"
  ),
  note = c(
    "DESeq2 was not applied because the course matrix contains normalized decimal expression values, not raw integer counts.",
    "A paired Wilcoxon test was used as a non-parametric sensitivity analysis on the same matched samples and log2 expression matrix.",
    survival_note
  )
)

write_tsv(
  method_notes,
  file.path(project_dirs$tables, "thca_optional_robustness_notes.tsv")
)

log_step(
  "06_optional_robustness completed",
  c(
    paste0("Student t-test DEGs: ", nrow(degs)),
    paste0("Wilcoxon DEGs: ", nrow(wilcox_degs)),
    paste0("Overlap DEGs: ", overlap_summary$value[overlap_summary$metric == "overlap_degs"]),
    survival_note,
    "DESeq2 skipped: normalized expression matrix, not raw counts."
  )
)

message("Optional robustness analyses completed.")
print(overlap_summary)
print(method_notes)
