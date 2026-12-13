"""Supplementary tables workbook for the Communications Medicine rewrite.
usage: python 10_build_supplementary_tables.py <project_root>"""
import os, sys, pandas as pd
root = sys.argv[1]; T = os.path.join(root, "commsmed", "tables"); D = os.path.join(root, "commsmed", "data")
rd = lambda f: pd.read_csv(os.path.join(T, f), sep="\t")
gsea = rd("R3_gsea_prerank_face_stratified.tsv.gz")
ext = os.path.join(T, "R3_gsea_prerank_face_stratified_external.tsv.gz")
if os.path.exists(ext): gsea = pd.concat([gsea[gsea.collection != "external"], pd.read_csv(ext, sep="\t")])
c7 = os.path.join(os.path.dirname(ext), "R3_gsea_prerank_face_stratified_C7.tsv.gz")  # C7 immunologic signatures, primary models
if os.path.exists(c7): gsea = pd.concat([gsea, pd.read_csv(c7, sep="\t")])
rk = rd("R3_face_stratified_rankings.tsv.gz")
part = rd("R3_participant_table.tsv"); part = part[[c for c in part.columns if c not in ("PPRN", "VUSRN", "genRN", "ga_birth_weeks")]]
sheets = {
 "ST1_participants": (part, "One row per pregnancy: offspring sex, maternal age, Bayley-III assessments (number, ages), mean composite scores and DD/TD classification per domain, RIN of each biopsy."),
 "ST2_Bayley_timing": (pd.concat([rd("R3_bayley_timing_by_group.tsv").assign(table="timing by group"), rd("R3_bayley_label_agreement.tsv").assign(table="classification agreement with mean-based label"), rd("R3_bayley_within_child_change.tsv").assign(table="within-child change")]), "Age at assessment by group (Wilcoxon), agreement of first/last/closest-to-24-month classification with the mean-based classification, and within-child score change."),
 "ST3_RNA_quality": (rd("R3_rna_quality_per_sample.tsv").merge(rd("R3_tissue_composition_sex_genes.tsv")[["sample", "fetal_fraction_Y_vs_paired_fetal"]], on="sample", how="left"), "Per biopsy: RIN, reads processed, % pseudo-aligned, transcript-length bias slope, ribosomal-protein score, and maternal/fetal Y-linked expression ratio (male pregnancies)."),
 "ST4_gene_level": (rk[rk.model == "base"].assign(nominal_highlight=lambda d: (d.P < 0.001) & (d.logFC.abs() >= 1)), "Primary face-stratified limma-voom DD vs TD (sex + maternal age + gestational age at birth) for all 18,972 genes. nominal_highlight = P < 0.001 and |log2FC| >= 1 (descriptive only; EBI3, maternal-facing motor, is the only gene at FDR < 0.05 within a comparison, and none passes pooled correction)."),
 "ST5_DE_summary": (pd.concat([rd("R3_DE_summary.tsv").assign(source="01_reviewer3_reanalysis.R"), rd("R3_face_stratified_DE_counts.tsv").assign(source="04_face_stratified_rankings.R (incl. RIN-PC1)")]), "Gene-level summaries per face, domain and model: base (sex + maternal age + gestational age at birth), without gestational age (noGA), without RN01, + age at assessment, + RIN, + RIN-PC1, continuous score. FDR05_within / pooled across 3 domains / pooled across 6 comparisons; nominal counts and chance expectation."),
 "ST6_pi0": (rd("R3_DE_pi0.tsv"), "Estimated proportion of genes without association (limma propTrueNull) per model."),
 "ST7_GSEA": (gsea, "Pre-ranked GSEA (GSEApy, 1,000 gene permutations, 5-1,000 genes, BH across collection) on moderated t statistics, per face, domain, model and collection (C2CP; C7 immunologic signatures, primary model only; published placental sets; GSE171381 cell-type markers). Positive NES = higher in DD."),
 "ST8_camera": (rd("R3_camera_face_stratified.tsv"), "camera (inter-gene correlation estimated from the data) for the same gene sets and models; BH within collection."),
 "ST9_sensitivity_RN01": (rd("R3_sensitivity_RN01_summary.tsv"), "Gene-level results with and without RN01 (child with the lowest scores in all three domains)."),
 "ST10_RIN_PC": (rd("R3_rinPC_info.tsv"), "RIN-PC1: genes used, variance explained, Spearman correlation with RIN, and comparison between DD and TD."),
 "ST11_external_sets": (pd.read_csv(os.path.join(D, "external_gene_sets_R5.tsv"), sep="\t"), "Membership of the published placental gene sets."),
 "ST12_Table1_P": (rd("R3_table1_P.tsv"), "Unadjusted between-group P values for Table 1 (Wilcoxon, Fisher or Welch t), per domain."),
}
out = os.path.join(root, "commsmed", "Supplementary_Tables_CommsMed_R3rewrite.xlsx")
with pd.ExcelWriter(out, engine="openpyxl") as xw:
    pd.DataFrame([(k, v[1]) for k, v in sheets.items()], columns=["Sheet", "Content"]).to_excel(xw, sheet_name="README", index=False)
    for k, (df, _) in sheets.items(): df.to_excel(xw, sheet_name=k[:31], index=False)
print(out)
