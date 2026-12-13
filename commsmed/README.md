# Communications Medicine version

Scripts for the Communications Medicine submission (face-stratified models). Each placental face is analysed separately with limma-voom (15 biopsies per model), comparing developmental delay (DD; mean Bayley-III composite score < 90) with typical development in the cognitive, language and motor domains. Covariates are offspring sex, standardized maternal age and standardized gestational age at birth. Pathways are tested with pre-ranked GSEA (gseapy, same settings as the round-4 scripts in `R/`) and with limma's camera. Sensitivity models add an RNA-degradation axis (RIN-PC1) or age at assessment, use continuous scores, exclude RN01, or drop gestational age.

Run every script from the project root, in this order:

| Script | Step |
|---|---|
| `01_reviewer3_reanalysis.R` | participant table, RNA quality, Y-linked tissue check, face-stratified limma-voom (all models), π0, camera |
| `02_sensitivity_RN01.R` | models without RN01 |
| `03_rin_gene_pcs.R` | RNA-degradation axis (RIN-PC1) and models adjusted for it |
| `04_face_stratified_rankings.R` | moderated-t rankings for GSEA, camera on all collections, gene-level counts |
| `05_gsea_prerank.py` | pre-ranked GSEA (`python commsmed/scripts/05_gsea_prerank.py "$PWD"`; about 15 min); add `C7` as a second argument for the MSigDB C7 immunologic signatures, primary models only (about 10 min) |
| `06_table1_by_group.R`, `13_table1_full.py` | Table 1 and between-group P values |
| `07_figures_1_2.R` | Figure 1 (Bayley-III timing) and Supplementary Figure 1 (gene-level P-value distributions) |
| `14_figures_per_domain.R` | Figures 2–4, one per domain: PCA, volcano plots for both faces, GSEA of selected sets |
| `08_figure3_genesets.R` | Figure 5: main gene sets across comparisons and sensitivity models |
| `16_supplementary_figures_R5.R` | Supplementary Figures 7–16, redrawn from the face-stratified models with the plot functions of `R/04_supplementary_figures.R`: C2 and C7 GSEA per domain, agreement between faces, published gene sets, pathway stability, cell-type marker sets |
| `10_build_supplementary_tables.py`, `11_summarize_genesets.py` | supplementary workbook and gene-set summary |

R scripts: `Rscript commsmed/scripts/<script>.R`. Python scripts take the project root as first argument. Results go to `commsmed/tables/` and `commsmed/figures/`.

## Inputs

Distributed here:

* `commsmed/data/external_gene_sets_R5.tsv`: published placental gene sets (Gao 2023 SARS-CoV-2 placenta signature; Ursini 2021, 2023; Cilleros-Portet 2025).
* `commsmed/data/round4/placenta_celltype_markers_GSE171381.gmt`: cell-type marker sets from control donors of GEO GSE171381.

Not distributed (participant data or large files), placed in the project root unless noted:

* `0_TableCode.tsv`: sample and participant metadata (one row per Bayley-III visit).
* `reviewer2_revision/results/cache/study_lengthScaledTPM_gene_counts.rds`: gene-level counts from kallisto via tximport (`countsFromAbundance = "lengthScaledTPM"`, as in `R/00_setup.R`).
* `reviewer2_yellow_revision_2026-09-08/tables/R2_external_gene_sets.tsv`: earlier version of the published gene sets, used by scripts 01 and 03.
* `commsmed/data/transcript_lengths.tsv`: `target_id` and `length` columns of any kallisto `abundance.tsv`.
* `Homo_sapiens.GRCh38.cdna.all.fa.gz` (Ensembl) and `c2.cp.v7.1.symbols.gmt` (MSigDB v7.1). Optional: `msigdb_C7.tsv` (msigdbr export with columns `gs_name`, `gene_symbol`) for the C7 run.
* The clinical spreadsheet read by script 12, which writes `commsmed/data/participant_clinical*.tsv` (read by scripts 01, 02, 04 and 13). Spelling differences between the spreadsheet's initials and the sequencing folder names go in a local `commsmed/data/initials_aliases.tsv` (columns `spreadsheet`, `sequencing`).

Requirements: R with data.table, edgeR, limma, ggplot2, ggrepel and patchwork; Python with gseapy, pandas, statsmodels, scipy, openpyxl and python-docx.
