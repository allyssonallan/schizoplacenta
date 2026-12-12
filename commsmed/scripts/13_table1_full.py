"""Table 1 by DD/TD per domain with clinical variables (data/participant_clinical_table1.tsv) and the study variables
(tables/R3_participant_table.tsv). Writes manuscript/table1.tsv and tables/R3_table1_P.tsv (unadjusted, descriptive).
usage: python 13_table1_full.py <project_root>"""
import os, sys, csv, statistics as st
from scipy.stats import fisher_exact, mannwhitneyu, ttest_ind
root = sys.argv[1]; R3 = os.path.join(root, "commsmed")
rd = lambda f: list(csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"))
clin = {r["participant"]: r for r in rd(os.path.join(R3, "data", "participant_clinical_table1.tsv"))}
part = {r["participant"].strip('"'): {k: v.strip('"') for k, v in r.items()} for r in rd(os.path.join(R3, "tables", "R3_participant_table.tsv"))}
P = sorted(part)
def num(x):
    try: return float(x)
    except (TypeError, ValueError): return None
def income_low(s):  # annual family income <= R$12,000 (~ USD 175/month in the earlier Table 1)
    if not s: return None
    s = s.replace(" ", "").lower(); return 1 if (s.startswith("até") or s.startswith("6.000-12.000") or s.startswith("6mil-12mil")) else 0
V = {  # name: (function participant -> value, kind)
 "Maternal age, years": (lambda p: num(part[p]["ageM"]), "c1"),
 "Multiracial (parda) ethnicity": (lambda p: None if not clin[p]["ethnicity"] else int(clin[p]["ethnicity"].strip() == "parda"), "b"),
 "Annual family income ≤ R$12,000": (lambda p: income_low(clin[p]["income"]), "b"),
 "Completed high school or higher": (lambda p: None if not clin[p]["education"] else int(("médio completo" in clin[p]["education"]) or ("superior" in clin[p]["education"])), "b"),
 "Gravidity": (lambda p: num(clin[p]["gravidity"]), "c1"),
 "Chronic hypertension": (lambda p: num(clin[p]["chronic_htn"]), "b"),
 "Gestational hypertension / preeclampsia": (lambda p: num(clin[p]["pe_ghtn"]), "b"),
 "Pre-existing diabetes": (lambda p: num(clin[p]["dm"]), "b"),
 "Gestational diabetes": (lambda p: num(clin[p]["gdm"]), "b"),
 "Obesity": (lambda p: num(clin[p]["obesity"]), "b"),
 "Urinary tract infection": (lambda p: num(clin[p]["uti"]), "b"),
 "Asthma": (lambda p: num(clin[p]["asthma"]), "b"),
 "Gestational age at symptom onset, weeks": (lambda p: num(clin[p]["ga_onset_days"]) / 7, "c1"),
 "Symptom onset to delivery, days": (lambda p: num(clin[p]["onset_to_delivery_days"]), "c1"),
 "Warning signs of severity": (lambda p: num(clin[p]["severity"]), "b"),
 "Caesarean delivery": (lambda p: int("cesáreo" in clin[p]["delivery"]), "b"),
 "Gestational age at birth, weeks": (lambda p: num(clin[p]["ga_days"]) / 7, "c1"),
 "Born before 37 weeks": (lambda p: int(num(clin[p]["ga_days"]) < 259), "b"),
 "Male sex": (lambda p: int(part[p]["sex"] == "M"), "b"),
 "Birth weight, g": (lambda p: num(clin[p]["birth_weight"]), "c0"),
 "5-minute Apgar score": (lambda p: num(clin[p]["apgar5"]), "c1"),
 "Neonatal intensive or intermediate care": (lambda p: num(clin[p]["nicu"]), "b"),
 "Assessments per child": (lambda p: num(part[p]["n_visits"]), "c1"),
 "Age at first assessment, months": (lambda p: num(part[p]["min_age"]), "c1"),
 "Age at last assessment, months": (lambda p: num(part[p]["max_age"]), "c1"),
 "Cognitive composite score": (lambda p: num(part[p]["cog"]), "c1"),
 "Language composite score": (lambda p: num(part[p]["lang"]), "c1"),
 "Motor composite score": (lambda p: num(part[p]["mot"]), "c1"),
 "RIN, fetal-facing": (lambda p: num(part[p]["RINrn"]), "c1"),
 "RIN, maternal-facing": (lambda p: num(part[p]["RINm"]), "c1"),
}
SECT = {"Maternal age, years": "MOTHER", "Gestational age at symptom onset, weeks": "COVID-19 AND DELIVERY",
        "Gestational age at birth, weeks": "NEWBORN", "Assessments per child": "BAYLEY-III", "RIN, fetal-facing": "PLACENTAL RNA"}
DOM = [("cog", "Cognitive"), ("lang", "Language"), ("mot", "Motor")]
groups = {d: {g: [p for p in P if part[p][d + "_grp"] == g] for g in ("DD", "TD")} for d, _ in DOM}
def cell(ps, f, kind):
    v = [f(p) for p in ps]; v = [x for x in v if x is not None]
    if kind == "b":
        n = len(v); k = int(sum(v)); return (f"{k}/{n} ({100 * k / n:.0f}%)" if n < len(ps) else f"{k} ({100 * k / n:.0f}%)") if n else "–"
    d = 0 if kind == "c0" else 1
    return f"{st.mean(v):.{d}f} ± {st.stdev(v):.{d}f}" if len(v) > 1 else (f"{v[0]:.{d}f}" if v else "–")
def pval(f, kind, dd, td):
    a = [f(p) for p in dd]; b = [f(p) for p in td]; a = [x for x in a if x is not None]; b = [x for x in b if x is not None]
    if kind == "b": return fisher_exact([[sum(a), len(a) - sum(a)], [sum(b), len(b) - sum(b)]])[1]
    return mannwhitneyu(a, b).pvalue
rows = [["", "", "Cognitive", "", "Language", "", "Motor", ""],
        ["Characteristic", "All (n = 15)"] + [f"{g} (n = {len(groups[d][g])})" for d, _ in DOM for g in ("DD", "TD")]]
prow = [["variable", "domain", "P", "test"]]
for name, (f, kind) in V.items():
    if name in SECT: rows.append([SECT[name]] + [""] * 7)
    miss = any(f(p) is None for p in P)
    rows.append([name + (" ¥" if miss else ""), cell(P, f, kind)] + [cell(groups[d][g], f, kind) for d, _ in DOM for g in ("DD", "TD")])
    for d, dn in DOM:
        if name.endswith("composite score"): continue
        prow.append([name, dn, f"{pval(f, kind, groups[d]['DD'], groups[d]['TD']):.3g}", "Fisher" if kind == "b" else "Wilcoxon"])
    if name == "Gestational age at birth, weeks":
        for d, dn in DOM:
            a = [f(p) for p in groups[d]["DD"]]; b = [f(p) for p in groups[d]["TD"]]
            prow.append([name, dn, f"{ttest_ind(a, b, equal_var=False).pvalue:.3g}", "Welch t"])
with open(os.path.join(R3, "manuscript", "table1.tsv"), "w", encoding="utf-8") as fh: csv.writer(fh, delimiter="\t").writerows(rows)
with open(os.path.join(R3, "tables", "R3_table1_P.tsv"), "w", encoding="utf-8") as fh: csv.writer(fh, delimiter="\t").writerows(prow)
for r in rows: print(" | ".join(r))
print(); [print(" ".join(r)) for r in prow if r[2] != "P" and float(r[2]) < 0.1]
