# Literature Support Filled Notes

Use this as the filled literature-support file for the final report and
presentation. It prioritizes strong sources for methods, databases, biological
interpretation, and the strongest gene/miRNA findings.

## Recommended Citation Strategy

Do not cite every top DEG. Cite:

- LRP1B, because it is the top DEG and has thyroid-cancer-specific literature.
- ECM/focal adhesion/cancer pathway literature, because this is the strongest
  enrichment theme.
- Enrichr, MIENTURNET, miRTarBase, TargetScan, and Benjamini-Hochberg for
  methods/database support.
- miR-335-5p and miR-124-3p, because they are the FDR-significant miRTarBase
  findings.
- GSE141690/GEO for the RMS exploratory extension.

## Top DEG Evidence

| Item | Project result | Literature support | Source/citation | Notes for report |
|---|---|---|---|---|
| LRP1B | Top DEG; down-regulated in THCA | LRP1B has thyroid-cancer-specific evidence of inactivation through copy-number loss, methylation, and miRNA-mediated mechanisms; the study describes LRP1B as a modulator of the extracellular environment in thyroid cancer cells. | Prazeres et al., Oncogene, 2011: [Chromosomal, epigenetic and microRNA-mediated inactivation of LRP1B...](https://www.nature.com/articles/onc2010512) | Strong support for discussing LRP1B as biologically plausible in thyroid cancer. Still avoid prognostic claims from our survival analysis. |
| LRP1B broader context | LRP1B is among strongest down-regulated genes in this project | LRP1B is widely discussed as a frequently altered putative tumor suppressor across cancers. | Review: [LRP1B: A Giant Lost in Cancer Translation](https://www.mdpi.com/1424-8247/14/9/836) | Useful for broad cancer context if needed. |
| MAP3K6 / MAPK context | MAP3K6 is up-regulated; KEGG/cancer signaling terms appear | MAPK-related signaling is a well-established cancer signaling axis; use this as pathway context rather than overclaiming MAP3K6 alone. | Use KEGG/GO enrichment plus general cancer pathway discussion; optional source to add if report needs it. | Safer to discuss pathway-level enrichment than a single-gene mechanistic claim. |
| PLCH1, SAMD1, RASSF9 | Top DEGs | Specific literature support is less central than for LRP1B. | Not essential for final citation shortlist unless a strong source is found. | Mention as top DEGs in table; do not build the biological story around them. |

## Functional Enrichment Evidence

| Item | Project result | Literature support | Source/citation | Notes for report |
|---|---|---|---|---|
| Extracellular matrix organization | Top GO term; FDR significant | ECM remodeling shapes tumor progression, invasion, metastasis, and tumor microenvironment behavior. | Review: [Concepts of extracellular matrix remodelling in tumour progression and metastasis](https://www.nature.com/articles/s41467-020-18794-x) | Strong biological context for GO and KEGG ECM-related results. |
| ECM-receptor interaction / focal adhesion | KEGG significant | ECM, receptor signaling, adhesion, and motility are closely linked to invasive tumor behavior. | Same ECM review above; optional thyroid-specific support from FAK thyroid cancer work: [Focal adhesion kinase as a marker of invasive potential in differentiated human thyroid cancer](https://pubmed.ncbi.nlm.nih.gov/8770310/) | Good bridge from enrichment to cancer phenotype. |
| Thyroid hormone generation | GO significant | Tissue-specific thyroid function signal appears in the DEG enrichment. | Can be interpreted directly as thyroid-specific biology; no major external citation required unless desired. | Useful in presentation because it shows the data retain thyroid biological identity. |
| p53 signaling / transcriptional misregulation in cancer / proteoglycans in cancer | KEGG significant | These terms support cancer-related interpretation of the DEG list. | Use KEGG/Enrichr result tables plus broad cancer pathway context. | Avoid claiming specific driver mechanisms unless supported separately. |

## MIENTURNET miRNA Evidence

| Item | Project result | Literature support | Source/citation | Notes for report |
|---|---|---|---|---|
| MIENTURNET | Used for miRNA-target enrichment and network analysis | MIENTURNET is designed for miRNA-target enrichment and network-based analysis from gene lists. | Licursi et al., BMC Bioinformatics, 2019: [MIENTURNET](https://link.springer.com/article/10.1186/s12859-019-3105-x) | Cite in methods. |
| TargetScan | 204 results; 0 FDR-significant families | TargetScan provides predicted miRNA target sites/families, so non-significant results should be interpreted as exploratory. | Agarwal et al., eLife, 2015: [Predicting effective microRNA target sites in mammalian mRNAs](https://elifesciences.org/articles/05005) | Cite in methods/limitations. |
| miRTarBase | 2069 results; 2 FDR-significant miRNAs | miRTarBase curates experimentally validated miRNA-target interactions. | miRTarBase original/update sources: [PMC miRTarBase](https://pmc.ncbi.nlm.nih.gov/articles/PMC3013699/); [miRTarBase 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7145596/) | Cite to justify stronger interpretation of miRTarBase than TargetScan. |
| hsa-miR-335-5p | miRTarBase significant; FDR = 1.34e-15; 213 interactions | miR-335 has thyroid-cancer-specific literature: downregulated in papillary thyroid cancer and suppressing growth/migration/invasion via ZEB2; another study links miR-335-5p to thyroid cancer invasion/metastasis via ICAM-1. | PubMed: [MicroRNA-335 is downregulated in papillary thyroid cancer...](https://pubmed.ncbi.nlm.nih.gov/29344210/); ScienceDirect page: [miR-335-5p targeting ICAM-1...](https://www.sciencedirect.com/science/article/pii/S0753332218327690) | Strong support for selecting miR-335-5p as a biologically relevant miRNA candidate. |
| hsa-miR-124-3p | miRTarBase significant; FDR = 1.62e-05; 112 interactions | Thyroid-cancer literature links circDOCK1-mediated miR-124 downregulation to thyroid cancer cell growth, migration, and invasion. Circulating miR-124-3p has also been discussed in thyroid nodule/cancer diagnostic context. | PubMed: [Circular RNA DOCK1 downregulates microRNA-124...](https://pubmed.ncbi.nlm.nih.gov/32584497/); PMC: [Circulating microRNA124-3p... thyroid nodules](https://pmc.ncbi.nlm.nih.gov/articles/PMC5356652/) | Good support, but be careful: our result is target-enrichment, not measured miRNA expression. |

## Methods / Database Evidence

| Item | Project result | Literature/method support | Source/citation | Notes for report |
|---|---|---|---|---|
| FDR correction | DEG threshold uses FDR <= 0.05 | Benjamini-Hochberg controls false discovery rate in multiple testing. | Benjamini & Hochberg, 1995: [Journal of the Royal Statistical Society Series B](https://academic.oup.com/jrsssb/article/57/1/289/7035855) | Cite in methods. |
| Enrichr | GO/KEGG enrichment | Enrichr is a gene-list enrichment web/server resource. | Original: [Chen et al., BMC Bioinformatics, 2013](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-14-128); update: [Enrichr 2016 update](https://pmc.ncbi.nlm.nih.gov/articles/PMC4987924/) | Cite in enrichment methods. |
| DESeq2 not used | Course matrix is normalized decimals | DESeq2 expects raw count data and should not be given transformed/normalized values as input. | DESeq2 vignette: [Analyzing RNA-seq data with DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) | Important methodological defense. |
| RMA expression | RMS matrix is log2 RMA | RMA expression measures are on log2 scale. | Bioconductor affy documentation: [rma function](https://rdrr.io/bioc/affy/man/rma.html) | Use only if explaining RMS units. |

## RMS Extension Evidence

| Item | Project result | Literature/source support | Source/citation | Notes for report |
|---|---|---|---|---|
| GSE141690 | 16 normal muscle, 66 RMS | GEO accession states genome-wide expression in 66 RMS and 16 normal muscle samples on Affymetrix Human Genome U133 Plus 2.0 Array. | NCBI GEO: [GSE141690](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141690) | Cite for dataset description. |
| RMS external dataset use | Exploratory projection, not validation | Published RMS bioinformatics work also references GSE141690 as a GEO dataset for RMS/normal muscle analysis. | Li et al., BMC Medical Genomics, 2019: [CDK1 and CCNB1 as potential diagnostic markers of rhabdomyosarcoma](https://bmcmedgenomics.biomedcentral.com/articles/10.1186/s12920-019-0645-x) | Optional. GEO accession alone is enough for dataset provenance. |

## Final Citation Shortlist

| Claim | Citation | Used in report? | Used in slides? |
|---|---|---|---|
| FDR / multiple testing | Benjamini & Hochberg 1995 | Yes | Maybe |
| Enrichr GO/KEGG analysis | Chen et al. 2013; Enrichr 2016 update | Yes | Maybe |
| MIENTURNET | Licursi et al. 2019 | Yes | Yes |
| miRTarBase validated interactions | miRTarBase original or 2020 update | Yes | Yes |
| TargetScan predicted interactions | Agarwal et al. 2015 | Yes | Maybe |
| LRP1B in thyroid cancer | Prazeres et al. Oncogene 2011 | Yes | Yes |
| ECM remodeling in cancer | Winkler et al. Nature Communications 2020 | Yes | Yes |
| miR-335 in PTC | PubMed 29344210 | Yes | Yes |
| miR-124 in thyroid cancer | PubMed 32584497 | Yes | Maybe |
| GSE141690 RMS dataset | NCBI GEO GSE141690 | Yes | Maybe |

## Interpretation Guardrails

- LRP1B is a strong DEG and has thyroid-cancer-specific support, but our
  survival analysis is not significant and should not be presented as
  prognostic evidence.
- TargetScan produced no FDR-significant miRNA families. Its network is useful
  as exploratory predicted evidence only.
- miRTarBase is the main miRNA-target result because two miRNAs pass FDR <=
  0.05 and the database is experimentally validated.
- RMS projection shows strong separation, but it is not validation of THCA
  biomarkers because the disease context and platform differ.
