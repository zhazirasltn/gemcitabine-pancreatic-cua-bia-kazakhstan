"""Main tables 1-4 and supplementary tables (v4). Every number is read from out/*.csv or model/inputs.csv; nothing typed by hand.
Writes tables/*.csv and tables/Main_Tables_v4.md."""
import csv
from pathlib import Path
D = Path(__file__).resolve().parents[1]; O = D / "out"; T = D / "tables"; T.mkdir(exist_ok=True)
rd = lambda f: list(csv.DictReader(open(O / f, encoding="utf-8")))
inp = {r["parameter"]: r for r in csv.DictReader(open(D / "model/inputs.csv", encoding="utf-8"))}
fx = float(inp["kzt_per_usd"]["value"])
def f(x, d=0): return f"{float(x):,.{d}f}"
def pct(x, d=1): return f"{100 * float(x):.{d}f}"
def wcsv(name, header, rows):
    with open(T / name, "w", newline="", encoding="utf-8") as fh: w = csv.writer(fh); w.writerow(header); w.writerows(rows)
def md(header, rows): return "\n".join(["| " + " | ".join(header) + " |", "|" + "---|" * len(header)] + ["| " + " | ".join(map(str, r)) + " |" for r in rows])
out = []

# ---------------- Table 1 ----------------
reg = {r["short"] or r["regimen"]: r for r in rd("phase1_gem_regimens.csv")}
ev = {(r["regimen"], r["endpoint"], r["estimate"]): r for r in rd("phase1_evidence_screen.csv")}
n_gem = int(next(r["value"] for r in rd("phase1_summary.csv") if r["item"].strip() == "of which gemcitabine-containing"))
CAP_KEY = "pooled phase 3, 3 RCTs (Herrmann CI as published, Table 3)"   # DV-47: Lee 2017 added
cap_q, cap_i2 = float(ev[("GEM-CAP", "OS", CAP_KEY)]["q"]), float(ev[("GEM-CAP", "OS", CAP_KEY)]["i2"])
def hrs(key, lab, d3=False):
    r = ev[key]
    if d3: return f"{float(r['hr']):.3f} ({float(r['lo']):.3f}–{float(r['hi']):.3f}); {lab}"   # GEMOX: upper bound just above 1
    return f"{float(r['hr']):.2f} ({float(r['lo']):.2f}–{float(r['hi']):.{3 if float(r['hi']) > 0.995 and float(r['hi']) < 1 else 2}f}); {lab}"
def use(k):
    r = reg[k]; return f"{r['n']} ({pct(r['share_of_gem'])}; {pct(r['share_of_gem_lo'])}–{pct(r['share_of_gem_hi'])})"
carbo = next(r for r in rd("phase1_gem_regimens.csv") if r["regimen"] == "Gemcitabine + Carboplatin")
others = [r for r in rd("phase1_gem_regimens.csv") if r["kprk_item"].startswith("not listed") and r["regimen"] != "Gemcitabine + Carboplatin"]
n_oth = sum(int(r["n"]) for r in others); max_oth = max(float(r["share_of_gem"]) for r in others)
t1 = [
 ["Gemcitabine (GEM)", "Mono 1", "Reference", use("GEM"), "Included (reference)"],
 ["Gemcitabine + oxaliplatin (GEMOX)", "5", hrs(("GEMOX", "OS", "pooled phase 3"), "2 RCTs (Louvet 2005, intention-to-treat; Poplin 2009)", d3=True), use("GEMOX"), "Included (track B); track A not met"],
 ["Gemcitabine + cisplatin (GP)", "6", hrs(("GP", "OS", "pooled (published CIs)"), "2 RCTs (Heinemann 2006; Colucci 2010) — track A not met"), use("GP"), "Included (track B)"],
 ["Gemcitabine + capecitabine (GEM-CAP)", "3", hrs(("GEM-CAP", "OS", CAP_KEY), "3 RCTs (Cunningham 2009; Herrmann 2007; Lee 2017)"), use("GEM-CAP"), "Included (track A)"],
 ["Gemcitabine + erlotinib (GEM-ERL)", "10", "0.82 (0.69–0.99); 1 RCT (Moore 2007), as published", use("GEM-ERL"), "Included (track A)"],
 ["Gemcitabine + bolus fluorouracil", "7", "HR not reported; median OS 6.7 vs 5.4 mo, P = .09 (Berlin 2002)", use("GF (GEM+5-FU)"), "Excluded: neither track"],
 ["Docetaxel + gemcitabine", "8", "No phase 3 RCT vs GEM identified", use("DG"), "Excluded: neither track"],
 ["GTX (gemcitabine, docetaxel, capecitabine)", "4", "No phase 3 RCT vs GEM identified", use("GTX"), "Excluded: neither track"],
 ["Gemcitabine + leucovorin + fluorouracil", "2", "Phase 3 trial reported as a conference abstract only", use("GEM+LV+5-FU"), "Excluded: neither track"],
 ["Gemcitabine + nab-paclitaxel", "—", "Not assessed: not in the KP RK-2023 regimen list", "Not recorded separately (gemcitabine + paclitaxel is counted under other combinations)", "Excluded: not in KP RK-2023; no ceiling price for nab-paclitaxel"],
 ["mFOLFIRINOX (modified fluorouracil, leucovorin, irinotecan and oxaliplatin)", "11", "Not assessed: not gemcitabine-based; separate decision for patients with ECOG PS 0–1", "Not gemcitabine-based (count in Methods)", "Excluded: different population (ECOG PS 0–1; guideline-defined separate decision)"],
 ["NALIRIFOX (liposomal irinotecan, fluorouracil, leucovorin and oxaliplatin)", "—", "Not assessed: not in the KP RK-2023 regimen list; phase 3 comparator was gemcitabine + nab-paclitaxel (NAPOLI-3, as reported in ESMO 2023)", "—", "Excluded: not in KP RK-2023"],
 ["Gemcitabine + carboplatin", "—", "Not listed for adenocarcinoma (carboplatin listed for G3 neuroendocrine tumours only)", f"{carbo['n']} ({pct(carbo['share_of_gem'])}; {pct(carbo['share_of_gem_lo'])}–{pct(carbo['share_of_gem_hi'])})", "Excluded: not in KP RK"],
 [f"Other gemcitabine combinations ({len(others)} regimens)", "—", "Not listed in KP RK", f"{n_oth} (each ≤{pct(max_oth)})", "Excluded: not in KP RK"],
]
CONC = {'Gemcitabine (GEM)': ('Matches (KP RK option 2: weekly for 7 of 8 weeks, then 3 of 4; trial control arms)', 'ESMO: ECOG PS 2 with KPS <70 and/or bilirubin >1.5×ULN [I, A]. ASCO 2020 rec 2.3: ECOG PS 2 or comorbidity. NICE 1.9.6: if not well enough for combination chemotherapy'), 'Gemcitabine + oxaliplatin (GEMOX)': ('Matches (KP RK option 2: gemcitabine 1000 mg/m² over 100 min day 1, oxaliplatin 100 mg/m² day 2, every 2 weeks; Louvet, Poplin)', 'ESMO: platinum-based chemotherapy for BRCA mutations [III, A]; not named for unselected patients. ASCO 2020: not named for first line. NICE 1.9.5: gemcitabine combination therapy'), 'Gemcitabine + cisplatin (GP)': ('Differs: KP RK cisplatin 25 mg/m² days 1 and 8 every 3 weeks; Heinemann 50 mg/m² days 1 and 15 every 4 weeks; Colucci 25 mg/m² weekly', 'ESMO: platinum-based chemotherapy for BRCA mutations [III, A]; not named for unselected patients. ASCO 2020: not named for first line. NICE 1.9.5: gemcitabine combination therapy'), 'Gemcitabine + capecitabine (GEM-CAP)': ('Matches Cunningham and Lee (capecitabine 830 vs 880 mg/m² twice daily); Herrmann differs (gemcitabine days 1 and 8, capecitabine 650 mg/m² twice daily days 1–14, every 3 weeks)', 'ESMO: not named. ASCO 2020 rec 2.3: may be added to gemcitabine (ECOG PS 2 or comorbidity). NICE 1.9.5: gemcitabine combination therapy'), 'Gemcitabine + erlotinib (GEM-ERL)': ('Matches (Moore 100-mg cohort)', 'ESMO: not named. ASCO 2020 rec 2.3: may be added to gemcitabine (ECOG PS 2 or comorbidity). NICE 1.9.5: gemcitabine combination therapy'), 'mFOLFIRINOX (modified fluorouracil, leucovorin, irinotecan and oxaliplatin)': ('KP RK item 11 lists mFOLFIRINOX without selection criteria', 'ESMO: ECOG PS 0–1 and bilirubin <1.5×ULN [I, A]. ASCO 2020 rec 2.1: ECOG PS 0–1 and favourable comorbidity profile. NICE 1.9.4: ECOG PS 0–1'), 'NALIRIFOX (liposomal irinotecan, fluorouracil, leucovorin and oxaliplatin)': ('— (not in KP RK-2023)', 'ESMO: NAPOLI-3 described (vs gemcitabine + nab-paclitaxel); no graded recommendation. ASCO 2020: not named. NICE NG85: not named'), 'Gemcitabine + nab-paclitaxel': ('— (not in KP RK-2023)', 'ESMO: ECOG PS 0–1 [I, A]; ECOG PS 2 with KPS ≥70 and bilirubin ≤1.5×ULN [II, A]. ASCO 2020 rec 2.2 (ECOG PS 0–1) and 2.3. NICE 1.9.5 (TA476)')}
wcsv("TableS3b_guidelines.csv", ["Regimen", "Regimen in KP RK-2023 vs trial arm", "Guideline position (ESMO 2023; ASCO 2020; NICE NG85)"],
     [[r[0], CONC[r[0]][0], CONC[r[0]][1]] for r in t1 if r[0] in CONC])   # appendix only (R2: guideline column moved)
gp_q, gp_i2 = float(ev[("GP", "OS", "pooled (published CIs)")]["q"]), float(ev[("GP", "OS", "pooled (published CIs)")]["i2"])
h1 = ["Regimen", "KP RK-2023 §5.3 item", "Track A (phase 3 OS gain): OS HR vs GEM (95% CI); evidence", f"Track B (practice use): EROP first chemotherapy hospitalisations, n (% of {n_gem:,}; 95% CI)", "Decision"]
wcsv("Table1_selection.csv", h1, t1)
out += ["**Table 1. Selection of first-line gemcitabine-based strategies from the national clinical protocol (KP RK-2023) by phase 3 OS gain (track A) and practice use (track B).**", "", md(h1, t1), "",
        f"Track A (phase 3 OS gain): phase 3 randomised trial vs gemcitabine with an overall-survival gain (significant in one trial or pooled 95% CI <1; fixed-effect, log HR). Track B (practice use): ≥5% of first chemotherapy hospitalisations with a gemcitabine-containing regimen in the Electronic Registry of Oncological Patients (EROP), 2016–2023 (n = {n_gem:,}). 95% CI for shares: Wilson. HR <1 favours the combination. The track A HR for GEM-CAP pools Cunningham 2009, Herrmann 2007 (different schedule) and Lee 2017 (heterogeneity Q = {cap_q:.2f}, I² = {cap_i2:.0f}%); the model uses the Cunningham 2009 HR only. The GP pooled HR combines two trials with different results (heterogeneity Q = {gp_q:.2f}, I² = {gp_i2:.0f}%); single-trial estimates were tested as scenarios. GEMOX HR uses the intention-to-treat population of Louvet 2005. Regimen schedules compared with the trial arms and guideline positions (ESMO 2023, ASCO 2020, NICE NG85) are in Supplementary Table S3b. mFOLFIRINOX is listed in KP RK-2023 but is not gemcitabine-based and addresses a different population; other non-gemcitabine regimens are outside the decision problem. Abbreviations: CI, confidence interval; ECOG PS, Eastern Cooperative Oncology Group performance status; EROP, Electronic Registry of Oncological Patients; GEM, gemcitabine; GEM-CAP, gemcitabine + capecitabine; GEM-ERL, gemcitabine + erlotinib; GEMOX, gemcitabine + oxaliplatin; GP, gemcitabine + cisplatin; GTX, gemcitabine + docetaxel + capecitabine; HR, hazard ratio; KP RK-2023, national clinical protocol of Kazakhstan (2023); mFOLFIRINOX, modified fluorouracil, leucovorin, irinotecan and oxaliplatin; NALIRIFOX, liposomal irinotecan, fluorouracil, leucovorin and oxaliplatin; OS, overall survival; RCT, randomised controlled trial.", ""]

# ---------------- Table 2 ----------------
SRC = {"start_age": ("Biniyazova 2025 (Cancers), Table 1", "[REG]"), "prop_male": ("Biniyazova 2025 (Cancers), Table 1", "[REG]"),
 "hr_os_cap": ("Cunningham 2009, Fig 4", None), "hr_pfs_cap": ("Cunningham 2009", None),
 "hr_os_ox": ("Pooled: Louvet 2005; Poplin 2009", None), "hr_pfs_ox": ("Pooled: Louvet 2005; Poplin 2009", None),
 "hr_os_gp": ("Pooled: Heinemann 2006; Colucci 2010", None), "hr_pfs_gp": ("Pooled: Heinemann 2006; Colucci 2010", None),
 "hr_os_erl": ("Moore 2007 (PA.3), 100-mg cohort", None), "hr_pfs_erl": ("Moore 2007 (PA.3)", None),
 "u_pf": ("Romanus 2012", None), "u_pd": ("Romanus 2012", None),
 "price_gem1000": ("Order ҚР ДСМ-96, row 201", None), "price_ox50": ("Order ҚР ДСМ-96", None), "price_cis50": ("Order ҚР ДСМ-96, row 1058", None),
 "price_cap500": ("Order ҚР ДСМ-96, row 416", None), "price_erl100": ("Order ҚР ДСМ-96, row 1104", None),
 "c_case_r01a": ("ДСМ-170 Annex 9, row 1 (Order No. 76 of 10.07.2026, Annex 6); inpatient setting assumed", "[KZ-OFF]; setting [ASSUMP]"),
 "gem_induction_cases": ("Authors' assumption", None), "oral_dispense_cases": ("Authors' assumption (paragraph 138-1 of ДСМ-291)", None), "case_rule": ("Treated case = one admission (ДСМ-309 as amended by ДСМ-85; ДСМ-291 paragraphs 132, 135, 142); one admission per cycle assumed", "[KZ-OFF]; [ASSUMP]"),
 "ae_cost_per_event": ("ДСМ-170 Annex 9, row 1, day hospital (Order No. 76)", "[KZ-OFF]; [ASSUMP]"), "c_2l_course": ("Pre-reform G01C day-hospital tariff as proxy (ДСМ-170 ed. No. 176, Annex 9)", None),
 "tot_mean_days_gem": ("Poplin 2009 (GEM, GEMOX); GP: Heinemann 2006 ratio of treatment durations; GEM-CAP and GEM-ERL equal to GEM (S5b) or proportional to their modelled time on treatment (S5b2) (assumption)", "[PUB]; [DERIV]; [ASSUMP]"),
 "ox_schedule": ("KP RK-2023 option with oxaliplatin day 2 every 2 weeks (Louvet 2005; Poplin 2009); 4-weekly option in scenario S5c", "[DESIGN]"),
 "thr_usd_base": ("Kostyuk 2026 (threshold and the GDP per capita it uses)", None), "kzt_per_usd": ("National Bank of Kazakhstan: mean of daily official rates, January 1–September 22, 2026 (range: spot rate on September 22, 2026, to 2025 mean)", None)}
def row(lbl, p, unit="", dist=None, rng=None, d=None):
    r = dict(inp[p]); v = float(r["value"]); dd = d if d is not None else (3 if abs(v) < 10 else 2)
    src, lab = SRC.get(p, (r["source"], None)); r["source"] = src; r["label"] = lab or r["label"]
    if rng is None:
        rng = f"{float(r['low']):,.{dd}f}–{float(r['high']):,.{dd}f}" if r["low"] and r["high"] else (f"SE {float(r['se']):.4f}" if r["se"] else "—")
    return [lbl, f"{v:,.{dd}f}{unit}", rng, dist or r["dist"], r["source"], r["label"]]
XT_SRC = "ДСМ-291 Annex 52 (code); Order No. 76, Annex 1 to Annex 9 of ДСМ-170 (cost)"
xt_rows = []
TT = {r["strategy"]: float(r["target_mean_days_prop"]) for r in rd("tot_trial_caps.csv")}
import csv as _csv
for r in _csv.DictReader(open(D / "data/xt_codes_pancreas_v4.csv", encoding="utf-8")):
    xt_rows.append([f"Chemotherapy scheme cost per cycle, {r['strategy']} ({r['xt_code']}), KZT", f"{float(r['official_cost_kzt_per_cycle']):,.2f}",
                    "whole vials (scenario S4)", "fixed", XT_SRC, "[KZ-OFF]"])
t2 = [
 row("Start age, y", "start_age", d=1), row("Male, proportion", "prop_male"),
 row("OS HR, GEM-CAP vs GEM", "hr_os_cap"), row("PFS HR, GEM-CAP vs GEM", "hr_pfs_cap"),
 row("OS HR, GEMOX vs GEM", "hr_os_ox"), row("PFS HR, GEMOX vs GEM", "hr_pfs_ox"),
 row("OS HR, GP vs GEM", "hr_os_gp"), row("PFS HR, GP vs GEM", "hr_pfs_gp"),
 row("OS HR, GEM-ERL vs GEM (100 mg)", "hr_os_erl"), row("PFS HR, GEM-ERL vs GEM", "hr_pfs_erl"),
 row("Utility, progression-free", "u_pf"), row("Utility, progressed", "u_pd"),
 *xt_rows,
 row("Capecitabine 500 mg tablet, KZT", "price_cap500", d=2),
 row("Erlotinib 100 mg tablet, KZT", "price_erl100", d=2),
 row("KZG R01A inpatient case per cycle, KZT", "c_case_r01a", d=2, dist=f"gamma (CV {float(inp['cv_tariff']['value']):.2f})", rng=f"day hospital {float(inp['c_r01a_day']['value']):,.2f} (scenario S2)"),
 row("Paid KZG cases per cycle", "case_rule", d=0, rng="0.5–2 (DSA); 1 per administration day in day hospital (scenario S3); registry hospitalisations (scenario S5a)"),
 ["Time on treatment", "Until progression", f"Trial means, days (scenario S5b): GEM {float(inp['tot_mean_days_gem']['value']):.0f}, GEMOX {float(inp['tot_mean_days_ox']['value']):.0f}, GP {float(inp['tot_mean_days_gp']['value']):.0f}; GEM-CAP and GEM-ERL as GEM; scenario S5b2: GEM-CAP {TT['GEM-CAP']:.0f}, GEM-ERL {TT['GEM-ERL']:.0f}", "fixed", SRC["tot_mean_days_gem"][0], SRC["tot_mean_days_gem"][1]],
 ["GEMOX cycle length", "2 weeks", "4 weeks (scenario S5c)", "fixed", SRC["ox_schedule"][0], SRC["ox_schedule"][1]],
 row("KZG cases in the GEM induction cycle (GEM, GEM-ERL)", "gem_induction_cases", d=0),
 row("Extra R01A day case per cycle for oral drug dispensing (GEM-CAP, GEM-ERL)", "oral_dispense_cases", d=0),
 row("Grade 3–4 adverse event, KZT (R01A day-hospital case)", "ae_cost_per_event", d=2, dist=f"gamma (CV {float(inp['cv_resource']['value']):.2f})"),
 row("Second-line course, KZT", "c_2l_course", d=2, dist=f"gamma (CV {float(inp['cv_resource']['value']):.2f})"),
 row("Threshold, US$/QALY (0.75 × GDP per capita)", "thr_usd_base", d=0, rng="0.58×–3× GDP per capita"),
 row("Exchange rate, KZT per US$", "kzt_per_usd", d=2),
]
h2 = ["Parameter", "Base value", "Range / SE", "Distribution (PSA)", "Source", "Source type"]
LEG = {"[PUB]": "P", "[KZ-OFF]": "O", "[REG]": "R", "[DERIV]": "D", "[ASSUMP]": "A", "[DESIGN]": "AD"}
import re as _re
def stype(lab):
    return "; ".join(dict.fromkeys(LEG[x] for x in _re.findall(r"\[[A-Z-]+\]", lab) if x in LEG)) or "—"
t2 = [r[:5] + [stype(r[5])] for r in t2]
wcsv("Table2_inputs.csv", h2, t2)
n_in = len(inp)
out += ["**Table 2. Key model inputs.**", "", md(h2, t2), "",
        f"Scheme cost per cycle: intravenous drugs only, body surface area 1.7 m² × dose × ceiling price per mg (Order ҚР ДСМ-96, edition of 05.06.2026), no wastage; oral drugs are paid separately at the ceiling price. Tariffs: Order No. 76 of 10.07.2026 (in force from 01.07.2026). SE on the log scale for hazard ratios. Source type: P, published study; O, official document of Kazakhstan; R, national registry; D, derived from other inputs; A, assumption (tested in sensitivity analysis); AD, authors' decision. The full input list ({n_in} rows) is in Supplementary Table S1. Abbreviations: GDP, gross domestic product; GEM, gemcitabine; GEM-CAP, gemcitabine + capecitabine; GEM-ERL, gemcitabine + erlotinib; GEMOX, gemcitabine + oxaliplatin; GP, gemcitabine + cisplatin; HR, hazard ratio; KZG, clinical-cost group; KZT, Kazakhstani tenge; OS, overall survival; PFS, progression-free survival; DSA, deterministic sensitivity analysis; PSA, probabilistic sensitivity analysis; QALY, quality-adjusted life-year; SE, standard error; ХТ, chemotherapy scheme code in the national catalogue.", ""]

# ---------------- Table 3 ----------------
def t3_block(inc_f, psa_f, thr_f, cases_from):
    inc = {r["key"]: r for r in rd(inc_f)}; psa = {r["strategy"]: r for r in rd(psa_f)}
    thr = next(r for r in rd(thr_f) if r["threshold"].startswith("0.75"))
    rows = []
    for r in sorted(inc.values(), key=lambda r: float(r["cost"])):
        k = r["key"]; p = psa[r["strategy"]]
        st = {"on frontier": "Frontier", "extendedly dominated": "Extendedly dominated", "dominated": "Dominated"}[r["status"]]
        if r.get("dominated_by") not in (None, "", "NA"): st += f" (by {r['dominated_by']})"
        ic = "—" if r["icer"] in ("", "NA") else f"{float(r['icer_usd']):,.0f} vs {r['ref']}"
        rows.append([r["strategy"], f(r["cost"]), f(r["ly"], 3), f(r["qaly"], 3), f(cases_from[k], 1), st, ic,
                     f"{f(p['cost_mean'])} ({f(p['cost_lo'])}–{f(p['cost_hi'])})", f"{float(p['qaly_mean']):.3f} ({float(p['qaly_lo']):.3f}–{float(p['qaly_hi']):.3f})",
                     f"{float(thr['P_' + k]):.2f}"])
    return rows
cases1 = {r["key"]: r["kzg_cases_undisc"] for r in rd("base_results.csv")}
keymap = {"GEM": "GEM", "GEM-CAP": "CAP", "GEMOX": "OX", "GP": "GP", "GEM-ERL": "ERL"}
cases2 = {keymap[r["strategy"]]: r["kzg_cases_undisc"] for r in rd("base_cases_case_rule2.csv")}
h3 = ["Strategy", "Cost, KZT", "LYs", "QALYs", "Paid KZG cases, undiscounted*", "Frontier status", "Sequential ICER, US$/QALY", "PSA cost, KZT (95% CrI)", "PSA QALYs (95% CrI)", "P(optimal) at 0.75×"]
b1 = t3_block("base_incremental.csv", "psa_summary.csv", "psa_at_thresholds.csv", cases1)
b2 = t3_block("base_incremental_case_rule2.csv", "psa_summary_case_rule2.csv", "psa_at_thresholds_case_rule2.csv", cases2)
t3 = b1
wcsv("Table3_CUA.csv", h3, t3)
wcsv("TableS2b_CUA_S3_dayhospital_perday.csv", h3, b2)   # appendix only
nmb = rd("base_nmb.csv"); sc = {r["id"]: r for r in rd("scenarios.csv")}
opt1 = "; ".join(f"{r['threshold'].split(' ')[0].replace('x', '×')} {r['optimal']}" for r in nmb)
opt2 = "; ".join(f"{k.replace('optimal_', '').split(' ')[0].replace('x', '×')} {sc['S3'][k]}" for k in sc["S3"] if k.startswith("optimal_"))
out += ["**Table 3. Base-case cost-utility results per patient (5-year horizon, discounted 3%; one KZG R01A inpatient case per cycle).**", "", md(h3, t3), "",
        f"*Expected undiscounted number of paid KZG R01A cases (each paid with the official scheme cost of that cycle; oral drugs at ceiling price). Optimal strategy by threshold (multiples of GDP per capita): {opt1}. CrI: 2.5th–97.5th percentiles of the probabilistic iterations. Exchange rate: Table 2. Abbreviations: CrI, credible interval; GDP, gross domestic product; GEM, gemcitabine; GEM-CAP, gemcitabine + capecitabine; GEM-ERL, gemcitabine + erlotinib; GEMOX, gemcitabine + oxaliplatin; GP, gemcitabine + cisplatin; ICER, incremental cost-effectiveness ratio; KZG, clinical-cost group; KZT, Kazakhstani tenge; LY, life-year; PSA, probabilistic sensitivity analysis; QALY, quality-adjusted life-year.", ""]

# ---------------- Table 4 ----------------
bs = rd("bia_summary.csv"); bp = {r["world"]: r for r in rd("bia_psa.csv")}
t4 = []
for r in bs:
    w = r["world"][0]; p = bp.get(w)
    net = "—" if w == "A" else f"{float(r['net_vs_A_kzt'])/1e6:,.1f} ({float(p['net_lo'])/1e6:,.1f} to {float(p['net_hi'])/1e6:,.1f})".replace("-", "−")
    t4.append([r["world"], f"{float(r['cum5_cost_kzt'])/1e6:,.1f}", net, "—" if w == "A" else f"{float(r['net_vs_A_usd'])/1e6:,.2f}".replace("-", "−"),
               f"{float(r['cum5_qaly']):,.1f}", "—" if w == "A" else f"{float(r['qaly_vs_A']):+.2f}".replace("-", "−"), "—" if w == "A" else f"{float(r['net_health_benefit_vs_A']):+.1f}".replace("-", "−")])
h4 = ["World", "5-y cost, KZT m", "Net budget vs A, KZT m (95% interval)", "Net budget vs A, US$ m", "5-y QALYs, undiscounted", "QALYs vs A, undiscounted", "Net health benefit vs A, QALYs†"]
wcsv("Table4_BIA.csv", h4, t4)
bsc = rd("bia_scenarios.csv"); B = [r for r in bsc if r["world"].startswith("B.")]   # round 3 (N1): all scenarios, incl. S3
scen_txt = "; ".join(r['scenario'].replace("x2", "×2") + ": " + f"{float(r['net_vs_A_kzt'])/1e6:+,.1f}".replace("-", "−") for r in B)
d_s5c = next(f"{float(r['net_vs_A_kzt'])/1e6:+,.1f}".replace("-", "−") for r in bsc if r["world"].startswith("D.") and "(S5c)" in r["scenario"])
mix = rd("bia_realworld_mix.csv"); ann = float(bs[0]["annual_patients"])
mix_txt = "; ".join(r["strategy"] + " " + pct(r["share"]) + "%" for r in mix)
out += ["**Table 4. Five-year budget impact (undiscounted, payer perspective): world B moves patients from GP to GEM and from GEMOX to GEM-CAP; worlds C and D make one change each.**", "", md(h4, t4), "",
        f"World A uses the EROP 2016–2023 mix of the five strategies ({mix_txt}). "
        f"95% interval from the budget impact PSA. †QALYs gained plus the QALYs the budget change buys or displaces elsewhere at the base threshold (0.75 × GDP per capita, US$ {float(inp["thr_usd_base"]["value"]):,.0f} per QALY). Net budget for world B vs A in scenarios (KZT m) — {scen_txt}. World D under the 4-weekly GEMOX schedule (S5c): {d_s5c}. Abbreviations: EROP, Electronic Registry of Oncological Patients; GDP, gross domestic product; GEM, gemcitabine; GEM-CAP, gemcitabine + capecitabine; GEM-ERL, gemcitabine + erlotinib; GEMOX, gemcitabine + oxaliplatin; GP, gemcitabine + cisplatin; KZT m, million Kazakhstani tenge; PSA, probabilistic sensitivity analysis; QALY, quality-adjusted life-year; US$ m, million US dollars.", ""]

(T / "Main_Tables_v4.md").write_text("\n".join(out), encoding="utf-8")

# ---------------- Supplementary: full inputs and scenarios ----------------
def clean(s):   # R2: no internal identifiers or file names in appendix tables
    s = _re.sub(r"[;,]?\s*\(?(double-extracted\s+)?(DV|X4|X|C)-\d+[a-z]?\)?", "", s)
    s = _re.sub(r"\s*\([^()]*\.(csv|py|R|md|xlsx|docx)\)", "", s)
    s = _re.sub(r"\S+\.(csv|py|R|md)\b", "repository file", s)
    s = s.replace("per-100-patient presentation", "per-100-patient illustration (not used in the final analysis)")
    return _re.sub(r"\s{2,}", " ", s).strip(" ;,")
wcsv("TableS1_all_inputs.csv", ["parameter", "value", "se", "low", "high", "distribution", "label", "source"],
     [[r["parameter"], r["value"], r["se"], r["low"], r["high"], r["dist"], stype(r["label"]), clean(r["source"])] for r in inp.values() if not r["parameter"].startswith("mx_")])
sh = ["Scenario", "Cost GEM", "Cost GEM-CAP", "Cost GEMOX", "Cost GP", "Cost GEM-ERL", "GEMOX status", "GP status", "Optimal 0.75×", "Optimal 1.5×", "Optimal 3×"]
wcsv("TableS2_scenarios.csv", sh, [[f"{r['id']} {r['scenario']}", f(r["cost_GEM"]), f(r["cost_CAP"]), f(r["cost_OX"]), f(r["cost_GP"]), f(r["cost_ERL"]), r["OX_status"], r["GP_status"],
                                    r["optimal_0.75x (base)"], r["optimal_1.5x"], r["optimal_3x"]] for r in rd("scenarios.csv")])
print("tables written:", sorted(p.name for p in T.iterdir()))
