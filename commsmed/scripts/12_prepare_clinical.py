"""Extract per-pregnancy clinical variables from 'Dados clínicos - paper transcriptoma.xlsx' (project root).
The sheet identifies pregnancies by initials + delivery date; these are matched to RN codes through the initials in the
sequencing folder names of 0_TableCode.tsv (spelling differences listed in the local file data/initials_aliases.tsv, not distributed) and the match is checked against
offspring sex, maternal age and the three DD/TD labels.
Writes (local only, not for the supplement):
  data/participant_clinical.tsv         participant, ga_birth_weeks   (read by scripts 01, 02, 04)
  data/participant_clinical_table1.tsv  variables for Table 1
usage: python 12_prepare_clinical.py <project_root>"""
import os, sys, csv, openpyxl
root = sys.argv[1]; out = os.path.join(root, "commsmed", "data")
ws = openpyxl.load_workbook(os.path.join(root, "Dados clínicos - paper transcriptoma.xlsx"), data_only=True).worksheets[0]
rows = [r for r in ws.iter_rows(values_only=True)][2:]
rows = [r for r in rows if r[1]]  # pregnancies only (drops the mean/SD rows)
alias = dict(l.rstrip("\n").split("\t") for l in list(open(os.path.join(out, "initials_aliases.tsv"), encoding="utf-8"))[1:])
tc = {}
for t in csv.DictReader(open(os.path.join(root, "0_TableCode.tsv")), delimiter="\t"):
    tc.setdefault(t["masctranscRN1"].split("_")[0], t)
# outcomes as analysed (mean of the 12-29-month visits in 0_TableCode.tsv)
vis = {}
for t in csv.DictReader(open(os.path.join(root, "0_TableCode.tsv")), delimiter="\t"):
    vis.setdefault(t["mascgenRN"], []).append(t)
def grp(rn, col): v = [float(x[col]) for x in vis[rn]]; return "DD" if sum(v) / len(v) < 90 else "TD"
C = dict(ga_w=102, ga_days=101, ga_onset_days=10, onset_to_delivery_days=13, severity=34, ethnicity=46, education=48, income=55,
         gravidity=57, chronic_htn=60, pe_ghtn=61, dm=62, gdm=63, obesity=66, uti=69, asthma=74, delivery=103, apgar5=106,
         sex=107, birth_weight=108, nicu=114, maternal_age=6)
recs = []
for r in rows:
    ini = "".join(ch for ch in r[1] if ch.isalpha()); ini = alias.get(ini, ini)
    t = tc[ini]; rn = t["mascgenRN"]
    sex = "M" if r[C["sex"]] == "masculino" else "F"
    checks = [sex == t["sex"], int(r[C["maternal_age"]]) == int(t["ageM"]),
              (r[3], r[4], r[5]) == (grp(rn, "QuantCRN"), grp(rn, "QuantLRN"), grp(rn, "QuantQRN"))]
    assert all(checks), (r[1], rn, checks)
    rec = {k: r[i] for k, i in C.items()}; rec["participant"] = rn; recs.append(rec)
assert len({x["participant"] for x in recs}) == 15
with open(os.path.join(out, "participant_clinical.tsv"), "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["participant", "ga_birth_weeks"])
    for x in recs: w.writerow([x["participant"], round(float(x["ga_days"]) / 7, 4)])
keys = ["participant"] + [k for k in C if k not in ("sex", "maternal_age")]
with open(os.path.join(out, "participant_clinical_table1.tsv"), "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(keys)
    for x in recs: w.writerow([x[k] for k in keys])
print("matched 15/15 on sex, maternal age and DD/TD labels")
