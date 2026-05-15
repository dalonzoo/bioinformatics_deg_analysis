# Verification Summary

Generated: 2026-05-15 18:00:55 CEST

## Overall Status

All tracked required deliverables are present.

## THCA Sample Counts

  condition n_samples
1    Normal        58
2     Tumor        58

## THCA DEG Summary

  deg_direction n_genes
1          down     462
2            up     490

## Key Parameters

              parameter                                                              value
1  comparison_direction                                           Tumor relative to normal
2            case_label                                                              Tumor
3         control_label                                                             Normal
4       paired_analysis                                                               TRUE
5     n_common_patients                                                                 58
6        iqr_percentile                                                                0.1
7         iqr_threshold                                                                  0
8       iqr_filter_rule keep genes with IQR strictly greater than the percentile threshold
9                thr_fc                                                                  2
10            thr_logfc                                                                  1
11             thr_padj                                                               0.05
12            test_type             paired Student t-test on matched tumor-normal patients

## MIENTURNET Summary

    database                                      evidence_type input_degs ids_found_by_mienturnet
1 TargetScan                Predicted miRNA-target interactions        952                     905
2 miRTarBase Experimentally validated miRNA-target interactions        952                     905
  ids_not_found_by_mienturnet n_enrichment_results n_fdr05       top_result top_p_value  top_fdr top_number_of_interactions
1                          47                  204       0 hsa-miR-124-3p.1    7.98e-03 6.66e-01                        108
2                          47                 2069       2   hsa-miR-335-5p    5.66e-19 1.34e-15                        213
                                                                                           interpretation
1              No TargetScan miRNA family passed FDR <= 0.05; interpret as exploratory predicted network.
2 miRTarBase identified FDR-significant validated miRNAs; strongest evidence for miRNA-target regulation.

## Wilcoxon Sensitivity

                           metric value
1                  student_t_degs   952
2                   wilcoxon_degs   952
3                    overlap_degs   952
4                  student_t_only     0
5                   wilcoxon_only     0
6 direction_concordant_in_overlap   952

## RMS Extension

                        item                                                                    value
1              geo_accession                                                                GSE141690
2                   platform                       GPL570 Affymetrix Human Genome U133 Plus 2.0 Array
3      normal_muscle_samples                                                                       16
4                rms_samples                                                                       66
5    top_thca_degs_requested                                                                       50
6 top_thca_degs_found_in_rms                                                                       48
7             interpretation Exploratory cross-context projection, not validation of THCA biomarkers.

## Missing Required Deliverables

None.

## Checklist Table

See `results/tables/project_deliverables_checklist.tsv`.
