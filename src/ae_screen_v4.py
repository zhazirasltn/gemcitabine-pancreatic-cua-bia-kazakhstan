"""DV-49 step 1: screen grade 3-4 adverse events against the [DESIGN] rule
(>=5% grade 3-4 in at least one arm of the model's source RCTs).
Arms screened = arms of modelled regimens: Cunningham 2009 GEM / GEM-CAP; PA.3 (Moore 2007) GEM / GEM-ERL;
E6201 (Poplin 2009) GEM / GEMOX; GIP-1 (Colucci 2010) GEM / GP. E6201 GEM-FDR arm is not a modelled regimen
(listed in the note only). Values transcribed twice from the project PDFs (pass 1 = table cell as printed;
pass 2 = recomputed from counts or a second location in the paper). Output: out/ae_screen_v4.csv."""
import csv
from pathlib import Path
D = Path(__file__).resolve().parents[1]
N = {"Cunningham:GEM": 247, "Cunningham:GEM-CAP": 251, "PA.3:GEM": 280, "PA.3:GEM-ERL": 282,
     "E6201:GEM": 264, "E6201:GEMOX": 263, "GIP-1:GEM": 189, "GIP-1:GP": 186}
LOC = {"Cunningham": "Cunningham 2009 Table 3 (No. and %)", "PA.3": "Moore 2007 Table 2 (grade 3/4 %) and Results text",
       "E6201": "Poplin 2009 Table 3 (grade 3 % + grade 4 %)", "GIP-1": "Colucci 2010 Table 3 (No. grade 3 + grade 4 [+5])"}
# (ae, trial:arm, count or None, printed % (pass 1), pass-2 note)
R = [
 # ---- Cunningham 2009 Table 3: No. (%) ----
 ("anaemia", "Cunningham:GEM", 14, 6, "14/247"), ("anaemia", "Cunningham:GEM-CAP", 9, 4, "9/251"),
 ("neutropenia", "Cunningham:GEM", 54, 22, "54/247"), ("neutropenia", "Cunningham:GEM-CAP", 87, 35, "87/251"),
 ("thrombocytopenia", "Cunningham:GEM", 14, 6, "14/247"), ("thrombocytopenia", "Cunningham:GEM-CAP", 28, 11, "28/251"),
 ("fever", "Cunningham:GEM", 6, 2, "cell '6294' = 6 (2) / 9 (4); 6/247"), ("fever", "Cunningham:GEM-CAP", 9, 4, "9/251"),
 ("nausea", "Cunningham:GEM", 15, 6, "15/247"), ("nausea", "Cunningham:GEM-CAP", 17, 7, "17/251"),
 ("vomiting", "Cunningham:GEM", 14, 6, "14/247"), ("vomiting", "Cunningham:GEM-CAP", 15, 6, "15/251"),
 ("fatigue (lethargy)", "Cunningham:GEM", 51, 21, "51/247"), ("fatigue (lethargy)", "Cunningham:GEM-CAP", 53, 21, "53/251"),
 ("diarrhoea", "Cunningham:GEM", 11, 4, "11/247"), ("diarrhoea", "Cunningham:GEM-CAP", 12, 5, "12/251"),
 ("stomatitis", "Cunningham:GEM", 2, 1, "cell '2162' = 2 (1) / 6 (2); text: comparable between arms"), ("stomatitis", "Cunningham:GEM-CAP", 6, 2, "6/251"),
 ("hand-foot syndrome", "Cunningham:GEM", 0, 0, "0/247"), ("hand-foot syndrome", "Cunningham:GEM-CAP", 10, 4, "10/251; text: only 4%"),
 # ---- PA.3 Moore 2007 Table 2 (%), text p.1962 ----
 ("diarrhoea", "PA.3:GEM", None, 2, "Table 2"), ("diarrhoea", "PA.3:GEM-ERL", None, 6, "Table 2"),
 ("fatigue (lethargy)", "PA.3:GEM", None, 15, "Table 2"), ("fatigue (lethargy)", "PA.3:GEM-ERL", None, 15, "Table 2"),
 ("infection", "PA.3:GEM", None, 16, "Table 2 'Infection (any)'"), ("infection", "PA.3:GEM-ERL", None, 17, "Table 2 'Infection (any)'"),
 ("rash", "PA.3:GEM", None, 1, "Table 2"), ("rash", "PA.3:GEM-ERL", None, 6, "Table 2"),
 ("stomatitis", "PA.3:GEM", None, 0, "Table 2"), ("stomatitis", "PA.3:GEM-ERL", None, 0.5, "Table 2 '<1' (coded 0.5)"),
 ("neutropenia", "PA.3:GEM", None, 27, "Results text p.1962"), ("neutropenia", "PA.3:GEM-ERL", None, 24, "Results text p.1962"),
 ("thrombocytopenia", "PA.3:GEM", None, 11, "Results text p.1962"), ("thrombocytopenia", "PA.3:GEM-ERL", None, 10, "Results text p.1962"),
 ("AST/ALT/bilirubin elevation", "PA.3:GEM", None, 8, "Results text: grade >=3 AST"), ("AST/ALT/bilirubin elevation", "PA.3:GEM-ERL", None, 11, "Results text: grade >=3 AST"),
 # ---- E6201 Poplin 2009 Table 3 (% grade 3 + grade 4; '<1' coded 0.5) ----
 ("anaemia", "E6201:GEM", None, 10, "haemoglobin 8 + 2"), ("anaemia", "E6201:GEMOX", None, 5.5, "haemoglobin 5 + <1"),
 ("leukopenia", "E6201:GEM", None, 16, "15 + 1"), ("leukopenia", "E6201:GEMOX", None, 12, "11 + 1"),
 ("neutropenia", "E6201:GEM", None, 33, "19 + 14"), ("neutropenia", "E6201:GEMOX", None, 22, "11 + 11"),
 ("thrombocytopenia", "E6201:GEM", None, 13, "platelets 12 + 1"), ("thrombocytopenia", "E6201:GEMOX", None, 11, "platelets 10 + 1"),
 ("fatigue (lethargy)", "E6201:GEM", None, 19, "18 + 1"), ("fatigue (lethargy)", "E6201:GEMOX", None, 17, "15 + 2"),
 ("anorexia", "E6201:GEM", None, 8, "8 + -"), ("anorexia", "E6201:GEMOX", None, 7.5, "7 + <1"),
 ("dehydration", "E6201:GEM", None, 5, "5 + -"), ("dehydration", "E6201:GEMOX", None, 4, "4 + -"),
 ("diarrhoea", "E6201:GEM", None, 3.5, "3 + <1"), ("diarrhoea", "E6201:GEMOX", None, 6, "6 + -"),
 ("nausea and vomiting", "E6201:GEM", None, 7, "7 + -"), ("nausea and vomiting", "E6201:GEMOX", None, 16, "15 + 1"),
 ("infection", "E6201:GEM", None, 1.5, "infection with grade 3-4 neutropenia 1 + <1"), ("infection", "E6201:GEMOX", None, 1, "<1 + <1"),
 ("AST/ALT/bilirubin elevation", "E6201:GEM", None, 8, "AST 3 + -; bilirubin 6 + 2 (larger of the two)"), ("AST/ALT/bilirubin elevation", "E6201:GEMOX", None, 7, "AST 5 + <1; bilirubin 5 + 2 (larger)"),
 ("sensory neuropathy", "E6201:GEM", None, 0, "0 + -"), ("sensory neuropathy", "E6201:GEMOX", None, 25, "25 + - (text p.3781: grade 3 in 10%)"),
 # ---- GIP-1 Colucci 2010 Table 3 (No. grade 3 + 4 [+5]) ----
 ("anaemia", "GIP-1:GEM", 2, 1, "2 + 0; text: grade 3 5% v 1%"), ("anaemia", "GIP-1:GP", 9, 5, "9 + 0 = 4.8%"),
 ("leukopenia", "GIP-1:GEM", 8, 4, "6 + 2"), ("leukopenia", "GIP-1:GP", 14, 7.5, "13 + 1"),
 ("neutropenia", "GIP-1:GEM", 26, 14, "22 + 4; text 14%"), ("neutropenia", "GIP-1:GP", 46, 25, "35 + 11; text 25%"),
 ("thrombocytopenia", "GIP-1:GEM", 10, 5, "10 + 0; text 5%"), ("thrombocytopenia", "GIP-1:GP", 29, 16, "22 + 7; text 16%"),
 ("fatigue (lethargy)", "GIP-1:GEM", 6, 3, "6 + 0"), ("fatigue (lethargy)", "GIP-1:GP", 10, 5, "10 + 0"),
 ("anorexia", "GIP-1:GEM", 1, 0.5, "1 + 0"), ("anorexia", "GIP-1:GP", 4, 2, "4 + 0"),
 ("nausea", "GIP-1:GEM", 2, 1, "2 + 0"), ("nausea", "GIP-1:GP", 5, 3, "5 + 0"),
 ("vomiting", "GIP-1:GEM", 1, 0.5, "1 + 0"), ("vomiting", "GIP-1:GP", 5, 3, "5 + 0"),
 ("diarrhoea", "GIP-1:GEM", 3, 2, "3 + 0"), ("diarrhoea", "GIP-1:GP", 1, 0.5, "0 + 1"),
 ("stomatitis", "GIP-1:GEM", 0, 0, "-"), ("stomatitis", "GIP-1:GP", 2, 1, "2 + 0"),
 ("AST/ALT/bilirubin elevation", "GIP-1:GEM", 14, 7, "liver 10 + 4"), ("AST/ALT/bilirubin elevation", "GIP-1:GP", 10, 5, "liver 7 + 3"),
 ("sensory neuropathy", "GIP-1:GEM", 0, 0, "-"), ("sensory neuropathy", "GIP-1:GP", 2, 1, "2 + 0"),
 ("other (heterogeneous)", "GIP-1:GEM", 12, 6, "7 + 3 + 2 grade 5 (hyperglycaemia, hypokalaemia, stroke, GI bleeding)"), ("other (heterogeneous)", "GIP-1:GP", 9, 5, "6 + 1 + 2 grade 5"),
]
MODELLED = {"neutropenia": "neut", "fatigue (lethargy)": "fatig", "diarrhoea": "diarr", "rash": "rash", "hand-foot syndrome": "hfs", "sensory neuropathy": "neuro"}
NAFEES = {"neutropenia": -0.08973, "fatigue (lethargy)": -0.07346, "diarrhoea": -0.0468, "rash": -0.03248, "nausea and vomiting": -0.04802,
          "nausea": -0.04802, "vomiting": -0.04802}
rows = []
for ae, ta, cnt, pct1, note in R:
    trial, arm = ta.split(":"); n = N[ta]
    pct2 = round(100 * cnt / n, 2) if cnt is not None else pct1
    agree = "agree" if cnt is None or abs(round(pct2) - pct1) <= 0.5 or abs(pct2 - pct1) <= 0.6 else "CHECK"
    rows.append(dict(ae=ae, trial=trial, arm=arm, n_events="" if cnt is None else cnt, N=n, pct_pass1=pct1, pct_pass2=pct2,
                     extraction=agree, source=LOC[trial], note=note))
# rule per AE (nausea and vomiting pooled: nausea, vomiting, 'nausea and vomiting')
grp = lambda a: "nausea and vomiting" if a in ("nausea", "vomiting", "nausea and vomiting") else a
best = {}
for r in rows:
    g = grp(r["ae"]); v = float(r["pct_pass2"])
    if v > best.get(g, (-1,))[0]: best[g] = (v, f'{r["trial"]} {r["arm"]}')
for r in rows:
    g = grp(r["ae"]); r["max_pct_any_arm"], r["max_arm"] = best[g]
    r["meets_rule_ge5"] = "yes" if best[g][0] >= 5 else "no"
    r["nafees_value"] = NAFEES.get(r["ae"], "")
    r["currently_modelled"] = "yes" if g in MODELLED else "no"
out = D / "out/ae_screen_v4.csv"
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
summ = {}
for g, (v, a) in best.items(): summ[g] = (v, a, "yes" if v >= 5 else "no", "yes" if g in MODELLED else "no")
with open(D / "out/ae_screen_summary_v4.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["ae", "max_pct_any_arm", "arm", "meets_rule_ge5", "currently_modelled"])
    for g in sorted(summ, key=lambda k: -summ[k][0]): w.writerow([g, *summ[g]])
chk = [r for r in rows if r["extraction"] != "agree"]
print("rows", len(rows), "extraction CHECK:", [(r["ae"], r["trial"], r["arm"], r["pct_pass1"], r["pct_pass2"]) for r in chk])
for g in sorted(summ, key=lambda k: -summ[k][0]): print(g, summ[g])
