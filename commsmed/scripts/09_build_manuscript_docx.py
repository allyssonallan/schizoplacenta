"""Build the Communications Medicine manuscript (.docx) from the markup files in commsmed/manuscript/.
Markup: TITLE:/RUNNING:/AUTHORS:/AFFIL:/CORR: lines; '# ' and '## ' headings; **bold**; [[HL]]...[[/HL]] = yellow
(points for coauthors to confirm or data still missing); {{TABLE1}}, {{LEGENDS}} placeholders.
Citations [n], [n, m], [n–m] use the R5 numbering and are renumbered by order of first appearance; unused references are dropped.
usage: python 09_build_manuscript_docx.py <project_root>"""
import re, sys, os, csv
from docx import Document
from docx.shared import Pt, Mm, RGBColor
from docx.enum.text import WD_COLOR_INDEX, WD_ALIGN_PARAGRAPH, WD_BREAK
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

root = sys.argv[1]; R3 = os.path.join(root, "commsmed"); MS = os.path.join(R3, "manuscript")
src = "\n".join(open(os.path.join(MS, f), encoding="utf-8").read() for f in sorted(os.listdir(MS)) if f.endswith(".md") and not f.startswith("."))
REFS = dict(enumerate([
 "O'Brien K, Wang Y. The placenta: a maternofetal interface. Annu Rev Nutr. 2023;43:301–325.",
 "Ursini G, Punzi G, Chen Q, Marenco S, Robinson JF, Porcelli A, et al. Convergence of placenta biology and genetic risk for schizophrenia. Nat Med. 2018;24:792–801.",
 "Tandon R, Nasrallah H, Akbarian S, Carpenter WT Jr, DeLisi LE, Gaebel W, et al. The schizophrenia syndrome, circa 2024: what we know and how that informs its nature. Schizophr Res. 2024;264:1–28.",
 "Howes OD, Bukala BR, Beck K. Schizophrenia: from neurochemistry to circuits, symptoms and treatments. Nat Rev Neurol. 2024;20:22–35.",
 "Eyles DW. How do established developmental risk-factors for schizophrenia change the way the brain develops? Transl Psychiatry. 2021;11:158.",
 "Schizophrenia Working Group of the Psychiatric Genomics Consortium. Biological insights from 108 schizophrenia-associated genetic loci. Nature. 2014;511:421–427.",
 "Trubetskoy V, Pardiñas AF, Qi T, Panagiotaropoulou G, Awasthi S, Bigdeli TB, et al. Mapping genomic loci implicates genes and synaptic biology in schizophrenia. Nature. 2022;604:502–508.",
 "Sullivan PF, Yao S, Hjerling-Leffler J. Schizophrenia genomics: genetic complexity and functional insights. Nat Rev Neurosci. 2024;25:611–624.",
 "Flinkkilä E, Keski-Rahkonen A, Marttunen M, Raevuori A. Prenatal inflammation, infections and mental disorders. Psychopathology. 2016;49:317–333.",
 "Cheslack-Postava K, Brown AS. Prenatal infection and schizophrenia: a decade of further progress. Schizophr Res. 2022;247:7–15.",
 "Paquin V, Lapierre M, Veru F, King S. Early environmental upheaval and the risk for schizophrenia. Annu Rev Clin Psychol. 2021;17:285–311.",
 "Knuesel I, Chicha L, Britschgi M, Schobel SA, Bodmer M, Hellings JA, et al. Maternal immune activation and abnormal brain development across CNS disorders. Nat Rev Neurol. 2014;10:643–660.",
 "Feigenson KA, Kusnecov AW, Silverstein SM. Inflammation and the two-hit hypothesis of schizophrenia. Neurosci Biobehav Rev. 2014;38:72–93.",
 "Kim E, Huh JR, Choi GB. Prenatal and postnatal neuroimmune interactions in neurodevelopmental disorders. Nat Immunol. 2024;25:598–606.",
 "Smithgall MC, Liu-Jarin X, Hamele-Bena D, Cimic A, Mourad M, Debelenko L, et al. Third-trimester placentas of severe acute respiratory syndrome coronavirus 2 (SARS-CoV-2)-positive women: histomorphology, including viral immunohistochemistry and in-situ hybridization. Histopathology. 2020;77:994–999.",
 "Edlow AG, Castro VM, Shook LL, Haneuse S, Kaimal AJ, Perlis RH. Sex-specific neurodevelopmental outcomes among offspring of mothers with SARS-CoV-2 infection during pregnancy. JAMA Netw Open. 2023;6:e234415.",
 "Kehdi RC, Silva MFS, Cavalcante LRL, Fiorenza NG, Viana M, Leite IB, et al. Cord blood cytokines/chemokines linked to delays in toddlers exposed to SARS-CoV-2 prenatally. Pediatr Res. 2025;98:1817–1826.",
 "Wang Q, Li J, Wang S, Deng Q, An Y, Xing Y, et al. Single-cell transcriptional profiling reveals cellular and molecular divergence in human maternal-fetal interface. Sci Rep. 2022;12:10892.",
 "Ursini G, Di Carlo P, Mukherjee S, Chen Q, Han S, Kim J, et al. Prioritization of potential causative genes for schizophrenia in placenta. Nat Commun. 2023;14:2613.",
 "Gao L, Mathur V, Tam SKM, Zhou X, Cheung MF, Chan LY, et al. Single-cell analysis reveals transcriptomic and epigenomic impacts on the maternal-fetal interface following SARS-CoV-2 infection. Nat Cell Biol. 2023;25:1047–1060.",
 "Lu-Culligan A, Chavan AR, Vijayakumar P, Irshaid L, Courchaine EM, Milano KM, et al. Maternal respiratory SARS-CoV-2 infection in pregnancy is associated with a robust inflammatory response at the maternal-fetal interface. Med (N Y). 2021;2:591–610.e10.",
 "Wu W-L, Hsiao EY, Yan Z, Mazmanian SK, Patterson PH. The placental interleukin-6 signaling controls fetal brain development and behavior. Brain Behav Immun. 2017;62:11–23.",
 "Bayley N. Bayley scales of infant and toddler development, third edition [Database record]. APA PsycTests; 2012. https://doi.org/10.1037/t14978-000.",
 "Madaschi V, Mecca TP, Macedo EC, Paula CS. Bayley-III scales of infant and toddler development: transcultural adaptation and psychometric properties. Paidéia (Ribeirão Preto). 2016;26:189–197.",
 "Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics. 2010;26:139–140.",
 "Robinson MD, Oshlack A. A scaling normalization method for differential expression analysis of RNA-seq data. Genome Biol. 2010;11:R25.",
 "Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biol. 2014;15:R29.",
 "Subramanian A, Tamayo P, Mootha VK, Mukherjee S, Ebert BL, Gillette MA, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. Proc Natl Acad Sci USA. 2005;102:15545–15550.",
 "Fang Z, Liu X, Peltz G. GSEApy: a comprehensive package for performing gene set enrichment analysis in Python. Bioinformatics. 2023;39:btac757.",
 "Cilleros-Portet A, Lesseur C, Marí S, Cosin-Tomas M, Lozano M, Irizar A, et al. Potentially causal associations between placental DNA methylation and schizophrenia and other neuropsychiatric disorders. Nat Commun. 2025;16:2431.",
 "Ursini G, Punzi G, Langworthy BW, Chen Q, Xia K, Cornea EA, et al. Placental genomic risk scores and early neurodevelopmental outcomes. Proc Natl Acad Sci USA. 2021;118:e2019789118.",
 "Seckl JR, Holmes MC. Mechanisms of disease: glucocorticoids, their placental metabolism and fetal 'programming' of adult pathophysiology. Nat Clin Pract Endocrinol Metab. 2007;3:479–488.",
 "Bale TL. The placenta and neurodevelopment: sex differences in prenatal vulnerability. Dialogues Clin Neurosci. 2016;18:459–464.",
 "Wu D, Smyth GK. Camera: a competitive gene set test accounting for inter-gene correlation. Nucleic Acids Res. 2012;40:e133.",
 "Gallego Romero I, Pai AA, Tung J, Gilad Y. RNA-seq: impact of RNA degradation on transcript quantification. BMC Biol. 2014;12:42.",
], start=1))

# ---- citation renumbering (body only; legends and table notes included)
CIT = re.compile(r"\[(\d+(?:\s*[–-]\s*\d+)?(?:\s*,\s*\d+(?:\s*[–-]\s*\d+)?)*)\]")
def expand(s):
    out = []
    for part in s.split(","):
        part = part.strip()
        if re.search(r"[–-]", part):
            a, b = [int(x) for x in re.split(r"\s*[–-]\s*", part)]; out += list(range(a, b + 1))
        else: out.append(int(part))
    return out
order = []
for m in CIT.finditer(src):
    for n in expand(m.group(1)):
        if n not in order: order.append(n)
newnum = {old: i + 1 for i, old in enumerate(order)}
def compress(nums):
    nums = sorted(set(nums)); out = []; i = 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1: j += 1
        out.append(f"{nums[i]}–{nums[j]}" if j - i >= 2 else (f"{nums[i]}, {nums[j]}" if j > i else f"{nums[i]}")); i = j + 1
    return ", ".join(out)
src = CIT.sub(lambda m: "[" + compress([newnum[n] for n in expand(m.group(1))]) + "]", src)

# ---- document
doc = Document()
sec = doc.sections[0]; sec.page_height, sec.page_width = Mm(297), Mm(210)
for side in ("left_margin", "right_margin", "top_margin", "bottom_margin"): setattr(sec, side, Mm(25))
ln = OxmlElement("w:lnNumType"); ln.set(qn("w:countBy"), "1"); ln.set(qn("w:restart"), "continuous"); sec._sectPr.append(ln)
st = doc.styles["Normal"]; st.font.name = "Arial"; st.font.size = Pt(11)
st.element.rPr.rFonts.set(qn("w:eastAsia"), "Arial"); st.paragraph_format.line_spacing = 2.0; st.paragraph_format.space_after = Pt(0)
for lvl, size in ((1, 13), (2, 11)):
    h = doc.styles[f"Heading {lvl}"]; h.font.name = "Arial"; h.font.size = Pt(size); h.font.bold = True; h.font.italic = (lvl == 2)
    h.font.color.rgb = RGBColor(0, 0, 0); h.paragraph_format.space_before = Pt(12); h.paragraph_format.space_after = Pt(0)
    h.paragraph_format.keep_with_next = True; h.paragraph_format.line_spacing = 2.0
# page numbers in footer
fp = sec.footer.paragraphs[0]; fp.alignment = WD_ALIGN_PARAGRAPH.CENTER; r = fp.add_run()
for t, v in (("begin", None), (None, "PAGE"), ("end", None)):
    if t: e = OxmlElement("w:fldChar"); e.set(qn("w:fldCharType"), t)
    else: e = OxmlElement("w:instrText"); e.set(qn("xml:space"), "preserve"); e.text = v
    r._r.append(e)

TOK = re.compile(r"(\[\[HL\]\]|\[\[/HL\]\]|\*\*)")
def add_runs(p, text, hl=False, bold=False, size=None):
    for piece in TOK.split(text):
        if piece == "[[HL]]": hl = True; continue
        if piece == "[[/HL]]": hl = False; continue
        if piece == "**": bold = not bold; continue
        if not piece: continue
        r = p.add_run(piece); r.bold = bold or None
        if hl: r.font.highlight_color = WD_COLOR_INDEX.YELLOW
        if size: r.font.size = Pt(size)
    return hl

def table1(doc):
    rows = list(csv.reader(open(os.path.join(MS, "table1.tsv"), encoding="utf-8"), delimiter="\t"))
    t = doc.add_table(rows=len(rows), cols=len(rows[0])); t.style = "Table Grid"
    for i, row in enumerate(rows):
        for j, val in enumerate(row):
            c = t.cell(i, j); c.text = ""; p = c.paragraphs[0]; p.paragraph_format.line_spacing = 1.0
            add_runs(p, val, bold=(i < 2 or (j == 0 and val.isupper())), size=8)
    if rows[0][1] == "" and rows[0][2]:
        for j in (2, 4, 6):
            mc = t.cell(0, j).merge(t.cell(0, j + 1))
            for extra in mc.paragraphs[1:]: extra._element.getparent().remove(extra._element)
            mc.paragraphs[0].alignment = 1
    widths = [Mm(44)] + [Mm(16.5)] * (len(rows[0]) - 1)
    for row in t.rows:
        for j, c in enumerate(row.cells): c.width = widths[j]

hl = False
for block in re.split(r"\n\s*\n", src.strip()):
    for line in block.split("\n"):
        line = line.rstrip()
        if not line: continue
        if line.startswith("TITLE: "):
            p = doc.add_paragraph(); add_runs(p, line[7:], bold=True, size=14); continue
        if line.startswith("RUNNING: "):
            p = doc.add_paragraph(); add_runs(p, "Running title: " + line[9:]); continue
        if line.startswith("AUTHORS: "):
            p = doc.add_paragraph(); p.paragraph_format.space_before = Pt(12); add_runs(p, line[9:]); continue
        if line.startswith("AFFIL: "):
            p = doc.add_paragraph(); p.paragraph_format.line_spacing = 1.15; add_runs(p, line[7:], size=10); continue
        if line.startswith("CORR: "):
            p = doc.add_paragraph(); p.paragraph_format.space_before = Pt(12); add_runs(p, "Corresponding author: " + line[6:]); continue
        if line.startswith("PAGEBREAK"):
            doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE); continue
        if line.startswith("## "):
            doc.add_heading(line[3:], level=2); continue
        if line.startswith("# "):
            doc.add_heading(line[2:], level=1); continue
        if line == "{{TABLE1}}": table1(doc); continue
        if line.startswith("{{FIG:"):
            f = line[6:-2]; doc.add_picture(os.path.join(R3, "figures", f), width=Mm(160)); continue
        if line == "{{REFERENCES}}":
            for old in order:
                p = doc.add_paragraph(); p.paragraph_format.line_spacing = 1.5; add_runs(p, f"{newnum[old]}. {REFS[old]}", size=10)
            continue
        p = doc.add_paragraph(); hl = add_runs(p, line, hl=hl)
out = os.path.join(R3, "Manuscript_CommsMed_R3rewrite.docx"); doc.save(out)
words = len(re.sub(r"\[\[/?HL\]\]|\*\*", "", src.split("# Introduction")[1].split("# Data availability")[0]).split())
print(out, "| main-text words (Introduction→Discussion end):", words, "| references:", len(order))
print("dropped refs (R5 numbers):", sorted(set(REFS) - set(order)))
