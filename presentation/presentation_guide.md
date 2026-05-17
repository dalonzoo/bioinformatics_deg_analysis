# TCGA-THCA Presentation Guide - 15 Slides

Questa e la versione estesa della guida per la presentazione. Rispetto alla
versione da 10 slide, qui diamo piu spazio a:

- contesto clinico;
- preprocessing;
- heatmap e PCA;
- GO e KEGG separati;
- MIENTURNET separato in workflow e risultati;
- robustezza e survival;
- RMS in due slide dedicate.

Durata consigliata: 13-16 minuti.

Regola: ogni slide deve avere un messaggio centrale. I dettagli tecnici si
dicono a voce, non si accumulano tutti nella slide.

## Palette e stile

Usa uno stile scientifico pulito:

```text
Background: bianco o grigio chiarissimo
Testo: #222222
Normal: #4E79A7
Tumor: #E15759
Accento verde: #59A14F
Accento arancione: #F28E2B
```

Evita slide troppo decorative. Il progetto e forte perche ha molti risultati:
lascia parlare i plot.

## File grafici da usare

Percorsi relativi da `project_raw`:

```text
results/plots/clinical/thca_condition_counts.png
results/plots/clinical/thca_ajcc_stage_counts.png
results/plots/clinical/thca_age_at_diagnosis.png
results/plots/thca/thca_iqr_distribution.png
results/plots/thca/thca_volcano_final_highlighted.png
results/plots/thca/thca_selected_deg_boxplot_LRP1B.png
results/plots/thca/thca_deg_heatmap_top_genes.png
results/plots/thca/thca_pca_final_degs.png
results/plots/enrichment/thca_enrichr_GO_Biological_Process_2021_dotplot.png
results/plots/enrichment/thca_enrichr_KEGG_2021_Human_dotplot.png
results/plots/mienturnet/mirtarbase_interactions_barplot.png
results/plots/mienturnet/mirtarbase_top_hub_network_highlight.png
results/plots/thca/thca_survival_km_LRP1B.png
results/plots/rms/rms_top_thca_degs_pca.png
results/plots/rms/rms_top_thca_degs_heatmap.png
results/plots/rms/rms_selected_thca_deg_boxplots.png
```

Quando carichi immagini su Canva, usa PNG per praticita. Se il testo di un
plot risulta poco nitido, usa il PDF corrispondente quando disponibile.

## Slide 1 - Title and Research Question

### Messaggio

Il progetto cerca una firma trascrizionale robusta che distingua tumore tiroideo
e tessuto normale appaiato.

### Layout

Titolo grande. Sotto, una riga con tre numeri:

```text
58 matched patients
58 Tumor + 58 Normal
952 final DEGs
```

### Testo in slide

```text
Differential Expression Analysis of TCGA-THCA
Tumor vs matched normal thyroid tissue
```

Bullet:

```text
Research question: which genes distinguish thyroid carcinoma from matched normal tissue?
Strategy: paired Tumor vs Normal comparison
Outputs: DEGs, pathways, miRNA-target candidates, robustness, RMS projection
```

### Cosa dire

"Il progetto parte da una domanda semplice: quali geni distinguono il tessuto
tumorale tiroideo dal tessuto normale dello stesso paziente? Da questa domanda
costruisco una pipeline completa: analisi differenziale, interpretazione
funzionale, livello miRNA, controlli di robustezza e una proiezione esplorativa
su un dataset esterno RMS."

## Slide 2 - Input Data and Matched Cohort

### Messaggio

La coorte finale e appaiata e bilanciata: 58 coppie Tumor-Normal.

### Figura

```text
results/plots/clinical/thca_condition_counts.png
```

### Layout

Plot a sinistra, box metodologico a destra.

### Testo in slide

```text
Input files
matrix_RNAseq_THCA.txt
clinical_thca.txt
```

```text
TCGA barcode sample codes
01 = primary tumor
11 = solid tissue normal
```

```text
Final cohort
58 matched patients
58 tumor samples
58 normal samples
116 total samples
```

### Cosa dire

"Ho identificato i campioni usando i codici standard TCGA: 01 per tumore
primario e 11 per normale. Ho mantenuto solo pazienti con entrambi i campioni,
quindi il dataset finale e composto da 58 coppie appaiate."

## Slide 3 - Clinical Context of the Cohort

### Messaggio

Le variabili cliniche descrivono la coorte, ma non sono usate per chiamare i
DEG.

### Figure

Usa due immagini:

```text
results/plots/clinical/thca_ajcc_stage_counts.png
results/plots/clinical/thca_age_at_diagnosis.png
```

Se vuoi una slide meno densa, usa solo AJCC stage e cita age a voce.

### Testo in slide

```text
Clinical metadata were used for cohort description
```

Bullet:

```text
AJCC pathologic stage
Age at diagnosis
Gender and vital status summaries available
Clinical plots are descriptive, not DEG-defining
```

### Cosa dire

"Questa slide serve a dimostrare che il dataset non e una scatola nera. Le
informazioni cliniche descrivono chi sono i pazienti inclusi. Pero la chiamata
dei DEG dipende dal confronto molecolare appaiato Tumor-Normal, non da questi
plot clinici."

## Slide 4 - Preprocessing and Filtering

### Messaggio

La matrice viene pulita e filtrata prima del test statistico.

### Figura

```text
results/plots/thca/thca_iqr_distribution.png
```

### Layout

Flow numerico a sinistra, distribuzione IQR a destra.

### Testo in slide

```text
55,150 imported gene symbols
51,150 after zero-mean filter
36,212 after IQR filter
```

```text
Expression scale:
log2(expression + 1)
```

```text
IQR threshold = 0
Genes with no variability were removed
```

### Cosa dire

"I geni importati erano 55,150. Dopo aver rimosso quelli con media zero in
entrambi i gruppi ne restano 51,150. Il filtro IQR rimuove geni non
informativi: in questo dataset la soglia e zero, quindi manteniamo geni con
variabilita osservata. Alla fine testiamo 36,212 geni."

## Slide 5 - Differential Expression Strategy

### Messaggio

Il metodo statistico e scelto in base al disegno appaiato e alla natura dei
dati.

### Layout

Tre colonne: Design, Test, DEG decision.

### Testo in slide

```text
Design
Matched Tumor-Normal patients
```

```text
Test
Paired Student t-test
logFC = mean(Tumor) - mean(Normal)
Benjamini-Hochberg FDR
```

```text
DEG threshold
abs(logFC) >= 1
FDR <= 0.05
```

Box in basso:

```text
DESeq2 was not used: input values are normalized decimals, not raw counts.
```

### Cosa dire

"Il logFC e Tumor meno Normal. Quindi se e positivo il gene e piu espresso nel
tumore; se e negativo e piu espresso nel normale. La correzione FDR controlla
il problema dei molti test simultanei."

## Slide 6 - Global DEG Results

### Messaggio

Il risultato centrale e una firma ampia di 952 geni differenzialmente espressi.

### Figura

```text
results/plots/thca/thca_volcano_final_highlighted.png
```

### Layout

Volcano grande. Box numerico a lato.

### Testo in slide

```text
952 final DEGs
490 up-regulated in tumor
462 down-regulated in tumor
```

```text
Top DEG example:
LRP1B, down-regulated in tumor
```

### Cosa dire

"Il volcano plot combina dimensione dell'effetto e significativita. Sull'asse x
c'e il logFC, sull'asse y il -log10(FDR). I geni evidenziati sono quelli che
superano entrambe le soglie. Il risultato non e un singolo gene isolato, ma una
firma abbastanza ampia."

## Slide 7 - LRP1B as a Representative Top DEG

### Messaggio

LRP1B rende concreta la firma differenziale e ha supporto biologico.

### Figura

```text
results/plots/thca/thca_selected_deg_boxplot_LRP1B.png
```

### Testo in slide

```text
LRP1B is the top-ranked DEG
Down-regulated in tumor
Paired lines show within-patient changes
Literature supports thyroid cancer relevance
```

Nota piccola:

```text
Differential expression finding, not a prognostic claim.
```

### Cosa dire

"LRP1B e utile come gene rappresentativo perche e forte statisticamente e
biologicamente interpretabile. Nel grafico le linee collegano lo stesso
paziente, quindi si vede il cambiamento matched. La letteratura supporta un
ruolo di LRP1B nel tumore tiroideo, ma non lo sto presentando come biomarcatore
prognostico."

## Slide 8 - Expression Pattern and THCA Sample Separation

### Messaggio

La firma DEG produce una struttura visuale coerente tra i campioni.

### Figure

```text
results/plots/thca/thca_deg_heatmap_top_genes.png
results/plots/thca/thca_pca_final_degs.png
```

### Layout

Heatmap a sinistra, PCA a destra. Se la heatmap diventa poco leggibile, metti
heatmap grande e PCA piccola in basso a destra.

### Testo in slide

```text
Heatmap: top DEG expression patterns
PCA: samples projected using DEG expression
PC1/PC2 are combinations of genes
```

### Cosa dire

"La heatmap e scalata per gene, quindi i colori indicano variazioni relative
all'interno di ogni gene. La PCA mostra ogni campione come un punto. Le
componenti principali non sono geni singoli: sono combinazioni lineari di molti
geni. Questi plot supportano visivamente la separazione, ma non sostituiscono
il test statistico."

## Slide 9 - GO Biological Process Enrichment

### Messaggio

I DEG convergono soprattutto su processi extracellulari e di matrice.

### Figura

```text
results/plots/enrichment/thca_enrichr_GO_Biological_Process_2021_dotplot.png
```

### Testo in slide

```text
148 significant GO Biological Process terms
```

Termini da citare:

```text
Extracellular matrix organization
Extracellular structure organization
Collagen fibril organization
Thyroid hormone generation
Positive regulation of cell motility
```

### Cosa dire

"Il GO enrichment mostra che la lista dei DEG non e casuale: molti geni
convergono su matrice extracellulare, struttura extracellulare e collagene.
Questo e coerente con il rimodellamento del microambiente tumorale. Il termine
thyroid hormone generation e interessante perche conserva un segnale
tessuto-specifico tiroideo."

## Slide 10 - KEGG Pathway Enrichment

### Messaggio

KEGG collega la firma a pathway di adesione, ECM e cancro.

### Figura

```text
results/plots/enrichment/thca_enrichr_KEGG_2021_Human_dotplot.png
```

### Testo in slide

```text
10 significant KEGG pathways
```

Pathway da citare:

```text
ECM-receptor interaction
Focal adhesion
p53 signaling pathway
Proteoglycans in cancer
Transcriptional misregulation in cancer
```

Nota:

```text
KEGG labels are pathway names, not diagnoses.
```

### Cosa dire

"KEGG conferma il tema ECM/focal adhesion. Alcune etichette KEGG sono nomi di
pathway tumorali, per esempio 'Small cell lung cancer', ma non significano che
il dataset sia di quel tumore: indicano insiemi di geni annotati in quel
pathway."

## Slide 11 - MIENTURNET Workflow and Database Meaning

### Messaggio

MIENTURNET aggiunge un livello regolatorio, ma bisogna distinguere predizione e
validazione.

### Layout

Schema a flusso:

```text
952 DEG symbols -> MIENTURNET -> TargetScan + miRTarBase
```

### Testo in slide

```text
Input: 952 DEG gene symbols
Recognized by MIENTURNET: 905/952
IDs not found: 47
```

```text
TargetScan = predicted miRNA-target families
miRTarBase = experimentally validated miRNA-target interactions
```

```text
TargetScan: 204 rows, 0 FDR-significant families
```

### Cosa dire

"TargetScan e utile per esplorare candidati predetti, ma nel mio caso non
produce risultati significativi dopo FDR. Quindi non lo uso come risultato
forte. miRTarBase ha un peso maggiore perche si basa su interazioni validate
sperimentalmente."

## Slide 12 - MIENTURNET Significant miRNA Results

### Messaggio

miRTarBase identifica due miRNA candidati significativi.

### Figure

```text
results/plots/mienturnet/mirtarbase_interactions_barplot.png
results/plots/mienturnet/mirtarbase_top_hub_network_highlight.png
```

### Testo in slide

```text
miRTarBase: 2069 rows
2 FDR-significant miRNAs
```

```text
hsa-miR-335-5p
FDR = 1.34e-15
213 interactions
```

```text
hsa-miR-124-3p
FDR = 1.62e-05
112 interactions
```

Box limite:

```text
miRNA expression was not measured directly.
This is target-enrichment evidence.
```

### Cosa dire

"Il risultato forte del livello miRNA e miRTarBase: due miRNA superano FDR
0.05. Pero bisogna formulare bene: non ho dati di espressione miRNA. Sto
dicendo che i DEG sono arricchiti per target noti di questi miRNA."

## Slide 13 - Robustness and Survival Analysis

### Messaggio

La lista DEG e robusta; la survival e esplorativa e non significativa.

### Figura opzionale

Usa solo se serve:

```text
results/plots/thca/thca_survival_km_LRP1B.png
```

Se la metti, riducila: non deve sembrare un risultato principale.

### Testo in slide

Colonna Robustness:

```text
Paired Wilcoxon DEGs: 952
Overlap with t-test DEGs: 952
Direction concordance: 952/952
```

Colonna Survival:

```text
LRP1B survival analysis
58 patients
4 events
HR = 2.91
p = 0.355
```

Conclusione:

```text
Robust DEG signature; survival underpowered and not significant.
```

### Cosa dire

"Il controllo Wilcoxon e molto utile per difendere la robustezza: usando un
test non parametrico appaiato ottengo gli stessi 952 DEG e la stessa direzione.
La survival invece non va venduta troppo: ha solo 4 eventi, p non significativa
e intervallo di confidenza ampio."

## Slide 14 - RMS External Dataset and Projection Strategy

### Messaggio

RMS e un'estensione esterna esplorativa, costruita proiettando i top DEG THCA.

### Layout

Schema in tre blocchi:

```text
TCGA-THCA top 50 DEGs
        -> match gene symbols on GPL570
GSE141690 RMS matrix
```

### Testo in slide

```text
External dataset: GSE141690
Platform: GPL570 Affymetrix Human Genome U133 Plus 2.0 Array
Samples: 16 normal muscle + 66 RMS
```

```text
Projection strategy:
Top 50 THCA DEGs requested
48 found in RMS
Expression matrix: log2 RMA microarray values
```

```text
Purpose: cross-context exploration, not biomarker validation.
```

### Cosa dire

"Qui ho aggiunto una domanda esplorativa: i geni piu forti in THCA catturano
anche struttura tumor-normal in un dataset completamente diverso? Ho usato
GSE141690, un dataset RMS su microarray GPL570. Dei top 50 THCA DEG, 48 erano
presenti anche nella piattaforma RMS."

### Punto da difendere

Non e validazione perche cambia malattia, tessuto e piattaforma. E una
proiezione cross-context.

## Slide 15 - RMS Results and Final Take-Home

### Messaggio

La proiezione RMS mostra separazione forte, ma resta esplorativa.

### Figure

Usa come figura principale:

```text
results/plots/rms/rms_top_thca_degs_pca.png
```

Se vuoi aggiungere una seconda immagine, usa piccola:

```text
results/plots/rms/rms_top_thca_degs_heatmap.png
```

### Testo in slide

```text
RMS PCA using projected THCA genes
PC1 variance explained: 28.4%
PC2 variance explained: 9.0%
PC1 Wilcoxon p-value: 9.04e-10
```

```text
Hierarchical clustering, k = 2:
Cluster 1: 16 normal muscle + 1 RMS
Cluster 2: 65 RMS
```

Messaggio finale:

```text
Robust matched THCA DEG signature linked to ECM/cancer biology and candidate
miRNA regulation, with RMS as exploratory external projection.
```

### Cosa dire

"La PCA RMS mostra una separazione forte lungo PC1. Anche il clustering e
coerente: un cluster contiene tutti i 16 normali e un solo RMS, mentre l'altro
contiene 65 RMS. Questo e interessante perche mostra che una selezione di geni
derivata da THCA cattura una forte differenza tumor-normal anche in RMS. Pero
la conclusione corretta resta prudente: e un risultato esplorativo, non una
validazione di biomarcatori THCA."

## Prompt Canva per la versione 15 slide

Usa questo prompt se vuoi costruire la presentazione manualmente in Canva:

```text
Create a clean, professional 15-slide university bioinformatics presentation
about a TCGA-THCA differential expression project.

Use a minimalist scientific style with a white or very light background, dark
gray text, and restrained accent colors matching the plots: blue #4E79A7 for
Normal and red #E15759 for Tumor. Avoid decorative backgrounds. Use large
figures, short text, and clear result boxes.

Slide 1: Title and research question. Title: "Differential Expression Analysis
of TCGA-THCA". Subtitle: "Tumor vs matched normal thyroid tissue". Show three
numbers: 58 matched patients, 58 Tumor + 58 Normal, 952 final DEGs.

Slide 2: Input data and matched cohort. Show matrix_RNAseq_THCA.txt and
clinical_thca.txt. Explain TCGA sample code 01 = primary tumor and 11 = solid
tissue normal. Include thca_condition_counts.png. Show 58 tumor + 58 normal =
116 total samples.

Slide 3: Clinical context. Include thca_ajcc_stage_counts.png and
thca_age_at_diagnosis.png. Explain that clinical plots describe the cohort but
do not define DEGs.

Slide 4: Preprocessing and filtering. Include thca_iqr_distribution.png. Show
55,150 imported gene symbols -> 51,150 after zero-mean filter -> 36,212 after
IQR filter. Mention log2(expression + 1) and IQR threshold = 0.

Slide 5: Differential expression strategy. Explain paired Student t-test,
logFC = mean(Tumor) - mean(Normal), Benjamini-Hochberg FDR, abs(logFC) >= 1 and
FDR <= 0.05. Include a clear note: DESeq2 was not used because the input matrix
contains normalized decimal values, not raw counts.

Slide 6: Global DEG results. Include thca_volcano_final_highlighted.png. Show
952 final DEGs, 490 up-regulated in tumor, 462 down-regulated in tumor, and
LRP1B as the top down-regulated DEG example.

Slide 7: LRP1B representative DEG. Include thca_selected_deg_boxplot_LRP1B.png.
Explain paired within-patient expression change. State that LRP1B is a strong
DEG with thyroid-cancer literature support, but not a prognostic claim.

Slide 8: Expression pattern and THCA sample separation. Include
thca_deg_heatmap_top_genes.png and thca_pca_final_degs.png. Explain heatmap row
scaling and that PCA PC1/PC2 are linear combinations of gene expression values.

Slide 9: GO Biological Process enrichment. Include
thca_enrichr_GO_Biological_Process_2021_dotplot.png. Show 148 significant GO
terms and emphasize extracellular matrix organization, extracellular structure,
collagen organization, thyroid hormone generation, and cell motility.

Slide 10: KEGG pathway enrichment. Include thca_enrichr_KEGG_2021_Human_dotplot.png.
Show 10 significant KEGG pathways. Emphasize ECM-receptor interaction, focal
adhesion, p53 signaling, proteoglycans in cancer, and transcriptional
misregulation in cancer. Add that KEGG labels are pathway names, not diagnoses.

Slide 11: MIENTURNET workflow and database meaning. Show 952 DEG symbols as
input, 905/952 recognized. Explain TargetScan as predicted interactions and
miRTarBase as experimentally validated interactions. State TargetScan had 204
rows but 0 FDR-significant miRNA families.

Slide 12: MIENTURNET significant miRNA results. Include
mirtarbase_interactions_barplot.png and optionally mirtarbase_top_hub_network_highlight.png.
Show miRTarBase: 2069 rows and 2 significant miRNAs. Highlight hsa-miR-335-5p
with FDR 1.34e-15 and 213 interactions, and hsa-miR-124-3p with FDR 1.62e-05
and 112 interactions. State that miRNA expression was not directly measured.

Slide 13: Robustness and survival. Show paired Wilcoxon recovered 952/952 DEGs
and direction concordance 952/952. Include LRP1B survival as exploratory:
58 patients, 4 events, HR 2.91, p = 0.355. State survival is underpowered and
not significant.

Slide 14: RMS external dataset and projection strategy. Explain GSE141690,
GPL570 Affymetrix Human Genome U133 Plus 2.0 Array, 16 normal muscle and 66 RMS
samples. Show the projection: top 50 THCA DEGs requested, 48 found in RMS.
Emphasize cross-context exploration, not formal validation.

Slide 15: RMS results and final take-home. Include rms_top_thca_degs_pca.png
and optionally rms_top_thca_degs_heatmap.png. Show PC1 variance explained 28.4%,
PC2 9.0%, PC1 Wilcoxon p-value 9.04e-10. Show clustering result: cluster 1 =
16 normal muscle + 1 RMS, cluster 2 = 65 RMS. Final message: robust matched
THCA DEG signature linked to ECM/cancer biology and candidate miRNA regulation,
with RMS as exploratory external projection.
```

## Cosa non dire

Evita queste frasi:

```text
LRP1B is a prognostic biomarker.
RMS validates the THCA biomarkers.
TargetScan identified significant miRNAs.
The enrichment proves the mechanism.
DESeq2 was skipped because it was easier.
```

Usa invece:

```text
LRP1B is a strong down-regulated DEG with literature support.
RMS is an exploratory cross-context projection.
TargetScan was exploratory; miRTarBase provided significant validated-target enrichment.
The enrichment suggests coherent biological processes.
DESeq2 was not appropriate because the input matrix contains normalized decimal expression values.
```

## Chiusura orale consigliata

"In conclusione, il progetto identifica una firma robusta di 952 geni
differenzialmente espressi in un confronto TCGA-THCA appaiato Tumor-Normal.
Questa firma e stabile anche con un test Wilcoxon appaiato e mostra un forte
segnale biologico legato a matrice extracellulare, adesione, struttura
extracellulare e pathway tumorali. LRP1B emerge come gene rappresentativo
down-regolato e supportato da letteratura. MIENTURNET aggiunge due candidati
miRNA basati su target validati, miR-335-5p e miR-124-3p. Le analisi survival e
RMS sono utili, ma interpretate con prudenza: la survival e sottodimensionata e
RMS e una proiezione esplorativa, non una validazione."
