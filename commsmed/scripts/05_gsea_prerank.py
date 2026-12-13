"""Pre-ranked GSEA on the face-stratified rankings (same settings as R4/R5: gseapy prerank, weighted KS,
1,000 gene permutations, 5-1,000 expressed genes, seed 1, BH FDR within collection x contrast).
usage: python 05_gsea_prerank.py <project_root> [collections, e.g. external]"""
import os, sys, warnings, pandas as pd, gseapy as gp
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")
root = sys.argv[1]; tab = os.path.join(root, "commsmed", "tables")
r4 = os.path.join(root, "commsmed", "data", "round4")  # round-4 data folder (link or copy)
def gmt(f):
    return {l.split("\t")[0]: [g for g in l.rstrip("\n").split("\t")[2:] if g] for l in open(f)}
ext = pd.read_csv(os.path.join(root, "commsmed", "data", "external_gene_sets_R5.tsv"), sep="\t")
coll = {"C2CP": gmt(os.path.join(root, "c2.cp.v7.1.symbols.gmt")),
        "external": ext.groupby("gene_set")["gene"].apply(list).to_dict(),
        "celltype": gmt(os.path.join(r4, "placenta_celltype_markers_GSE171381.gmt"))}
c7f = os.path.join(root, "msigdb_C7.tsv")  # MSigDB C7 immunologic signatures (msigdbr export); primary model only, as in R5
if os.path.exists(c7f): coll["C7"] = pd.read_csv(c7f, sep="\t").groupby("gs_name")["gene_symbol"].apply(list).to_dict()
elif len(sys.argv) > 2 and "C7" in sys.argv[2].split(","):
    raise SystemExit(f"C7 was requested but {c7f} is missing; provide an msigdbr export with gs_name and gene_symbol columns.")
only = sys.argv[2].split(",") if len(sys.argv) > 2 else [k for k in coll if k != "C7"]  # optional subset of collections
coll = {k: v for k, v in coll.items() if k in only}
rk = pd.read_csv(os.path.join(tab, "R3_face_stratified_rankings.tsv.gz"), sep="\t")
out = []
for (face, dom, mod), g in rk.groupby(["face", "domain", "model"]):
    rnk = g[["gene", "t"]].dropna().sort_values("t", ascending=False).drop_duplicates("gene")
    for cn, sets in coll.items():
        if cn == "C7" and mod != "base": continue
        names = list(sets); res = []
        for i in range(0, len(names), 400):  # chunks of 400 sets, as in R4/R5
            ch = {k: sets[k] for k in names[i:i + 400]}
            res.append(gp.prerank(rnk=rnk.set_index("gene")["t"], gene_sets=ch, min_size=5, max_size=1000, permutation_num=1000,
                                  seed=1, threads=4, outdir=None, verbose=False).res2d)
        r = pd.concat(res).rename(columns={"Term": "gene_set", "NOM p-val": "PValue", "Lead_genes": "leading_edge"})
        pv = r["PValue"].astype(float).clip(lower=1e-3).values  # P floor = 1/nperm
        r["PValue"] = pv; r["FDR"] = multipletests(pv, method="fdr_bh")[1]  # BH across the whole collection
        r["NGenes"] = r["Tag %"].str.split("/").str[1].astype(int); r["NES"] = r["NES"].astype(float)
        r["face"], r["domain"], r["model"], r["collection"] = face, dom, mod, cn
        out.append(r[["face", "domain", "model", "collection", "gene_set", "NGenes", "NES", "PValue", "FDR", "leading_edge"]])
    print(face, dom, mod, flush=True)
sfx = "" if len(sys.argv) <= 2 else "_" + "_".join(only)
pd.concat(out).to_csv(os.path.join(tab, f"R3_gsea_prerank_face_stratified{sfx}.tsv.gz"), sep="\t", index=False)
