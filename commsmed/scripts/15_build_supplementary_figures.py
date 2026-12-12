"""Supplementary Figures document (Supplementary_Figures_CommsMed_R3rewrite.docx).
Legends are read from manuscript/.supp_fig<k>_legend.txt; images from figures/SuppFig<k>_*.png.
usage: python 15_build_supplementary_figures.py <project_root>"""
import os, sys, glob
from docx import Document
from docx.shared import Mm, Pt
root = sys.argv[1]; W = os.path.join(root, "commsmed")
doc = Document(); st = doc.styles["Normal"]; st.font.name = "Arial"; st.font.size = Pt(11)
sec = doc.sections[0]; sec.page_width, sec.page_height = Mm(210), Mm(297)
for m in ("left_margin", "right_margin", "top_margin", "bottom_margin"): setattr(sec, m, Mm(25))
doc.add_paragraph().add_run("Supplementary Figures").bold = True
titles = {1: "Distribution of gene-level P values in the six primary comparisons."}
for png in sorted(glob.glob(os.path.join(W, "figures", "SuppFig*_*.png"))):
    k = int(os.path.basename(png)[7:].split("_")[0])
    doc.add_picture(png, width=Mm(160))
    p = doc.add_paragraph(); p.add_run(f"Supplementary Figure {k}. {titles.get(k, '')} ").bold = True
    p.add_run(open(os.path.join(W, "manuscript", f".supp_fig{k}_legend.txt"), encoding="utf-8").read().strip())
out = os.path.join(W, "Supplementary_Figures_CommsMed_R3rewrite.docx"); doc.save(out); print(out)
