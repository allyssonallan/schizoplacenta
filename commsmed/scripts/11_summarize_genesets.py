"""Numbers for the Results text: GSEA and camera summaries per face x domain x model.
usage: python 11_summarize_genesets.py <project_root>"""
import os, sys, pandas as pd
root = sys.argv[1]; T = os.path.join(root, "commsmed", "tables")
g = pd.read_csv(os.path.join(T, "R3_gsea_prerank_face_stratified.tsv.gz"), sep="\t")
ext = os.path.join(T, "R3_gsea_prerank_face_stratified_external.tsv.gz")
if os.path.exists(ext): g = pd.concat([g[g.collection != "external"], pd.read_csv(ext, sep="\t")])
c = pd.read_csv(os.path.join(T, "R3_camera_face_stratified.tsv"), sep="\t")
m = g.merge(c[["face", "domain", "model", "collection", "gene_set", "PValue", "FDR"]].rename(columns={"PValue": "camP", "FDR": "camFDR"}),
            on=["face", "domain", "model", "collection", "gene_set"], how="left")
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
print("== sets at GSEA FDR<0.05 / camera FDR<0.05 per collection")
s = m.groupby(["collection", "model", "face", "domain"]).agg(tested=("NES", "size"), gsea_FDR05=("FDR", lambda x: (x < 0.05).sum()),
     up=("NES", lambda x: 0), cam_FDR05=("camFDR", lambda x: (x < 0.05).sum()), cam_minFDR=("camFDR", "min")).reset_index()
s["up"] = m.assign(u=(m.FDR < 0.05) & (m.NES > 0)).groupby(["collection", "model", "face", "domain"]).u.sum().values
print(s.to_string())
key = ["KEGG_RIBOSOME", "REACTOME_EUKARYOTIC_TRANSLATION_ELONGATION", "REACTOME_EUKARYOTIC_TRANSLATION_INITIATION", "REACTOME_INTERFERON_ALPHA_BETA_SIGNALING",
       "GSE171381 Syncytiotrophoblast (STB) markers", "GSE171381 Villous cytotrophoblast (CTB) markers", "GSE171381 Hofbauer cell markers", "GSE171381 Endothelial cell markers"]
print("== key sets")
print(m[m.gene_set.isin(key) & m.model.isin(["base", "rinPC1", "noRN01"])][["gene_set", "model", "face", "domain", "NES", "FDR", "camP", "camFDR"]]
      .sort_values(["gene_set", "model", "face", "domain"]).round(4).to_string())
print("== NES correlation with primary (C2CP)")
b = m[(m.collection == "C2CP") & (m.model == "base")].set_index(["face", "domain", "gene_set"]).NES
for mod in ["noRN01", "rinPC1", "continuous"]:
    o = m[(m.collection == "C2CP") & (m.model == mod)].set_index(["face", "domain", "gene_set"]).NES
    j = pd.concat([b, o], axis=1, keys=["b", "o"]).dropna()
    print(mod, j.groupby(level=[0, 1]).apply(lambda d: round(d.b.corr(d.o, method="spearman"), 2)).to_dict())
