"""Build model/inputs.csv (v4) = v3 inputs + GP and scenario rows. GP effects are read from out/phase1_evidence_screen.csv (code-derived)."""
import csv, math
from pathlib import Path
D = Path(__file__).resolve().parents[1]
rows = list(csv.DictReader(open(D / "v3/model/inputs.csv", encoding="utf-8")))
cols = list(rows[0].keys())
ev = {(r["regimen"], r["endpoint"], r["estimate"]): r for r in csv.DictReader(open(D / "out/phase1_evidence_screen.csv"))}
def e(reg, ep, est): r = ev[(reg, ep, est)]; return float(r["hr"]), float(r["se"]), float(r["lo"]), float(r["hi"]), float(r["lnhr"])
def add(p, val, label, source, se="", lo="", hi="", dist="fixed", cat="", rid="", note=""):
    rows.append(dict(parameter=p, value=repr(val) if isinstance(val, float) else str(val), se=se, low=lo, high=hi, dist=dist, category=cat, label=label, source=source, register_id=rid, note=note))
h, se, lo, hi, ln = e("GP", "OS", "pooled (published CIs)")
add("hr_os_gp", h, "[DERIV] from [PUB]", "Fixed-effect pooling of Heinemann 2006 (HR 0.80; CI 0.59-1.08 from Colucci 2010 Fig 4) and Colucci 2010 (HR 1.10, 0.89-1.35); src/phase1_evidence_screen.py", se, lo, hi, "lognormal (SE on log scale)", "effect", "G1", f"lnHR {ln:.5f}")
h, se, lo, hi, ln = e("GP", "PFS", "pooled")
add("hr_pfs_gp", h, "[DERIV] from [PUB]", "Fixed-effect pooling of Heinemann 2006 (PFS HR 0.75, SE from log-rank P=.053) and Colucci 2010 (PFS HR 0.97, 0.80-1.19)", se, lo, hi, "lognormal (SE on log scale)", "effect", "G2", f"lnHR {ln:.5f}")
h, se, lo, hi, ln = e("GP", "PFS", "Colucci 2010 alone")
add("hr_pfs_gp_colucci", h, "[PUB]", "Colucci 2010 Results: PFS HR 0.97 (0.80-1.19) (reference only)", se, lo, hi, "lognormal", "scenario", "G2")
add("price_cis20", 1362.15, "[KZ-OFF]", "MoH Order ҚР ДСМ-96 Annex 1 (ed. 05.06.2026), Adilet 20.09.2026, row 1057: cisplatin 20 mg/20 ml vial", cat="cost_drug", rid="C0f")
add("price_cis50", 2612.17, "[KZ-OFF]", "MoH Order ҚР ДСМ-96 Annex 1 (ed. 05.06.2026), Adilet 20.09.2026, row 1058: cisplatin 50 mg vial", cat="cost_drug", rid="C0f")
add("cis_mg_m2", 25.0, "[KZ-OFF]", "KP RK-2023 section 5.3 item 6 (GP): cisplatin 25 mg/m2 d1 and d8 every 21 days", cat="cost_drug", rid="C3c", note="Heinemann 2006: 50 mg/m2 d1+15 q28; Colucci 2010: 25 mg/m2 weekly")
add("gp_cycle_weeks", 3.0, "[KZ-OFF]", "KP RK-2023 section 5.3 item 6: gemcitabine 1000 mg/m2 + cisplatin d1 and d8, every 21 days", cat="cost_drug", rid="C3c")
add("gp_kzg_per_course", 1.0, "[ASSUMP]", "one KZG G01C day-hospital case per 21-day GP course (d1+d8); 0.75 = one case per 28 days (scenario)", lo="0.75", hi="2", cat="resource", rid="C4", note="Request #1 (payment rule) open")
for a, val, note in [("neut", 46 / 186, "grade 3 35 + grade 4 11 of 186"), ("fatig", 10 / 186, "grade 3 10 of 186"), ("diarr", 1 / 186, "grade 4 1 of 186"),
                     ("rash", 0.0, "skin grade 3-4: 0"), ("neuro", 2 / 186, "neuropathy grade 3 2 of 186")]:
    add(f"p_{a}_gp", a and val, "[PUB]", f"Colucci 2010 Table 3, gemcitabine + cisplatin arm (n=186): {note}", dist="beta (n from trial)", cat="ae_incidence", rid="G3")
add("n_ae_gp", 186.0, "[PUB]", "Colucci 2010 GP safety population (Table 3)", cat="ae_incidence", rid="G3")
add("baseline_hr_scale_os", 1.0, "[DESIGN]", "Real-world survival scenario: HR applied to the GEM baseline OS (1 = off; scenario value computed in analyses_v4.R)", cat="setting")
add("baseline_hr_scale_pfs", 1.0, "[DESIGN]", "Real-world survival scenario: same HR applied to baseline PFS [ASSUMP when on]", cat="setting")
add("reg_median_os_years", 0.33, "[REG]", "Biniyazova 2026 Sci Rep, Results (survival analysis): median OS of non-resected hospitalised patients 0.33 years", cat="validation", rid="V1")
add("reg_os5y", 0.112, "[REG]", "Biniyazova 2026 Sci Rep: 5-year survival of non-resected patients 11.2% (95% CI 10.2-12.2)", lo="0.102", hi="0.122", cat="validation", rid="V1")
add("reg_median_os_months_cancers", 2.86, "[REG]", "Biniyazova 2025 Cancers section 3.3: median survival 2.86 months (all incident cases 2014-2023)", cat="validation", rid="V2")
add("reg_os5y_cancers", 0.109, "[REG]", "Biniyazova 2025 Cancers section 3.3: 5-year survival 10.9% (10.31-11.56)", cat="validation", rid="V2")
add("bia_coverage_mult", 1.0, "[DESIGN]", "BIA patients multiplier; 2 = registry under-capture scenario (Sci Rep Discussion: incident hospitalisation rate twice lower than incidence)", lo="1", hi="2", cat="population")

# ---- 2026 payment reform (Order No.76 of 10.07.2026; DSM-291 ed. No.52), see claude/v4/KZG_payment_rule_note.md ----
add("c_case_r01a", 227378.83, "[KZ-OFF]", "Order No.76 of 10.07.2026, Annex 6 (new Annex 9 to DSM-170), row 1 KZG R01A 'ЗНО без хирургического лечения', round-the-clock inpatient (cost-weight 1.2947); in force from 01.07.2026. Setting: round-the-clock inpatient chemotherapy, one admission per cycle (GEM d1,8,15; GP d1-d8; GEMOX d1-2) [ASSUMP] (DV-52: tested by day-hospital scenarios S2/S3 and registry cases S5)", cat="cost_service", rid="C4b", note="day hospital 90,955.04 (scenario S2)")
add("c_r01a_day", 90955.04, "[KZ-OFF]", "as c_case_r01a: R01A day hospital", cat="cost_service", rid="C4b")
add("gem_induction_cases", 2.0, "[ASSUMP]", "KZG cases in the 8-week GEM induction (7 weekly doses; GEM and GEM-ERL): 2 admissions (weeks 1 and 5); thereafter one case per 4-week cycle (d1,8,15); DSA 1-2", lo="1", hi="2", cat="setting", rid="C4")
add("oral_dispense_cases", 0.0, "[ASSUMP]", "extra R01A day-hospital case per cycle to dispense oral capecitabine/erlotinib (DSM-291 p.138-1; GEM-CAP, GEM-ERL); base 0 (dispensed within the chemotherapy admission or via ALO); DSA 0-1", lo="0", hi="1", cat="setting", rid="C4")
add("c_kzg_g01c_case", 440832.01, "[KZ-OFF]", "pre-reform G01C 'ЗНО органов пищеварения с ХТ', round-the-clock inpatient (cost-weight 3.1826), drug inside; MoH Order ҚР ДСМ-170/2020 ed. No.176 (31.12.2025), Annex 9 row 33; scenario S1 (Jan-Jun 2026); day tariff 424,127.33", cat="cost_service", rid="C4")
add("c_kzg_r06a_inpatient", 167046.88, "[KZ-OFF]", "pre-reform R06A 'ЗНО без специфического лечения', round-the-clock inpatient (cost-weight 1.206); ДСМ-170 ed. No.176, Annex 9 row 99; cost per grade 3-4 AE in scenario S1", cat="cost_service", rid="C7")
add("c_r01a_inpatient", 227378.83, "[KZ-OFF]", "Order No.76 of 10.07.2026, Annex 6, row 1 KZG R01A, inpatient (cost-weight 1.2947)", cat="cost_service", rid="C4b")
add("c_2l_course", 424127.33, "[ASSUMP]", "cost per second-line chemotherapy course: pre-reform all-inclusive G01C day case (DSM-170 ed. No.176, Annex 9 row 33) used as proxy for R01A case + second-line drugs (second-line regimen not specified); same for all strategies; DSA +/-50%", lo="212063.665", hi="636190.995", cat="cost_service", rid="C8")
add("case_rule", 1.0, "[ASSUMP]", "1 = one KZG case per chemotherapy cycle (GEMOX d1-d2 in one admission: 339 combined records in EROP); 2 = one case per administration day (GEM 3, GP 2, GEMOX 1 per cycle) - scenario", cat="setting", rid="C4")
for s_, val in [("GEM", 1117/805), ("OX", 554/339), ("GP", 302/203)]:
    add(f"reg_hosp_{s_}", val, "[DERIV] from [REG]", f"Biniyazova 2026 Suppl. Table 6: chemotherapy hospitalisations 1-6 with the regimen / first hospitalisations (GEM 805+204+68+34+6 = 1117 / 805; GEMOX 339+160+38+10+5+2 = 554 / 339; GP 203+62+25+8+3+1 = 302 / 203)", cat="validation", rid="V3")
add("reg_hosp_CAP", 1117/805, "[ASSUMP]", "GEM-CAP: GEM value used (registry n=11 too small)", cat="validation", rid="V3")
add("reg_hosp_ERL", 1117/805, "[ASSUMP]", "GEM-ERL: GEM value used (registry n=2 too small)", cat="validation", rid="V3")
for k_ in ["GEM", "CAP", "OX", "GP", "ERL"]:
    add(f"case_mult_{k_}", 1.0, "[DESIGN]", "multiplier on cases per patient (registry-hospitalisation scenario; 1 = off)", cat="setting")
for r in rows:
    if r["parameter"] == "costing_approach":
        r["value"] = "3.0"; r["label"] = "[DESIGN]"; r["source"] = "From 01.07.2026: 3 = KZG R01A inpatient case per cycle (c_case_r01a) + IV drugs at DSM-96 ceiling price (+ oral drugs, DSM-291 p.138-1); 1 = G01C case with drug inside (pre-July 2026, scenario); 2 = drugs only (v3 approach B, not used)"
    if r["parameter"] == "ae_cost_per_event":
        r["value"] = "227378.83"; r["label"] = "[ASSUMP] mapping to [KZ-OFF] tariff"; r["source"] = "one R01A inpatient case per grade 3-4 AE (Order No.76, Annex 6, row 1; R06A no longer in Annex 9 from 01.07.2026); DSA low = R01A day case 90,955.04; pre-reform scenario uses R06A inpatient 167,046.88"; r["low"] = "90955.04"; r["high"] = "341068.245"
    if r["parameter"] == "ox_kzg_per_course":
        r["low"] = "1"; r["high"] = "2"; r["note"] = "range 1 (d1-d2 in one admission) to 2 (two admissions)"
    if r["parameter"] == "gp_kzg_per_course":
        r["low"] = "1"; r["high"] = "2"
NOTE_FIX = {  # description text only; values unchanged (DV-35)
    "ox_kzg_per_course": "KZG R01A cases per 2-weekly GEMOX cycle (d1-d2 in one admission); DSA 1-2",
    "gp_kzg_per_course": "KZG R01A cases per 21-day GP cycle (d1+d8); 1 = rule 1 (base), 2 = rule 2 (one case per administration day); DSA 1-2",
    "n_kzg_second_line": "number of second-line cost units (c_2l_course, pre-reform G01C all-inclusive proxy) per patient receiving second-line treatment",
}
for r in rows:
    if r["parameter"] in NOTE_FIX: r["source"] = NOTE_FIX[r["parameter"]]
# ---- 12.10.2026: official chemotherapy scheme costs (DSM-291 Annex 52); case-counting rule from official documents (DV-52, replaces expert label) ----
DOC_RULE = "a treated case runs from admission to discharge (Order ҚР ДСМ-309/2020 as amended by ҚР ДСМ-85), so a continuous stay is paid as one KZG case (ДСМ-291 pp.132, 135, 142) [KZ-OFF]; one admission per chemotherapy cycle [ASSUMP] (DV-52)"
for r in rows:
    if r["parameter"] == "vial_wastage":
        r["value"] = "0.0"; r["label"] = "[KZ-OFF]"
        r["source"] = ("0 = IV drug cost per cycle equals the official cost of the chemotherapy scheme code (DSM-291 Annex 52; Order No.76 of 10.07.2026, "
                       "Annex 1 to Annex 9 of DSM-170: BSA 1.7 m2 x dose x DSM-96 ceiling price per mg, no wastage; GEM XT.2024.203, GEM-CAP XT.2024.68, "
                       "GEMOX XT.2024.69, GP XT.2024.73, GEM-ERL XT.2024.208; reproduced to <1 KZT, out/check_xt_costs.csv); 1 = whole vials (scenario S4)")
    if r["parameter"] == "case_rule":
        r["label"] = "[KZ-OFF] + [ASSUMP]"; r["source"] = "1 = one KZG R01A case per chemotherapy cycle: " + DOC_RULE + "; 2 = one case per administration day, possible only in day-hospital care; scenario S3 with R01A day tariff (appendix)"
    if r["parameter"] in ("ox_kzg_per_course", "gp_kzg_per_course"):
        r["label"] = "[KZ-OFF] + [ASSUMP]"; r["low"] = "0.5"; r["high"] = "2"
        r["source"] = ("KZG R01A cases per 2-weekly GEMOX cycle (d1-d2 in one admission)" if r["parameter"].startswith("ox") else "KZG R01A cases per 21-day GP cycle (d1-d8 in one admission)") + "; " + DOC_RULE + "; DSA 0.5-2"
for r in rows:
    if r["parameter"] == "rw_n_gp": r["source"] = "Biniyazova 2026 Suppl. Table 6: gemcitabine + cisplatin (modelled in v4)"
for r in rows:
    if r["parameter"].startswith("rw_n_") or r["parameter"] in ("start_age", "prop_male"): r["label"] = "[REG]"
# ---- DV-43: GEMOX OS HR from Louvet intention-to-treat population (was per-protocol) ----
h, se_, lo_, hi_, ln_ = e("GEMOX", "OS", "pooled phase 3")
for r in rows:
    if r["parameter"] == "hr_os_ox":
        r.update(value=repr(h), se=repr(se_), low=f"{lo_:.3f}", high=f"{hi_:.3f}", note=f"lnHR {ln_:.5f}",
                 source="Fixed-effect pooling of Louvet 2005 ITT (HR 1.18 [0.94-1.51] GEM vs GEMOX, n = 326, p.3512-3513, inverted) and Poplin 2009 (HR 0.88 [0.73-1.05]); src/phase1_evidence_screen.py")
    if r["parameter"] == "hr_pfs_ox":
        r["source"] = r["source"] + "; Louvet PFS reported for the per-protocol population only (n = 313)"
# ---- DV-48: GEMOX PFS inputs must be reproduced by src/phase1_evidence_screen.py to 1e-4 ----
for par, key in (("hr_pfs_ox", "pooled phase 3 (model input hr_pfs_ox)"), ("hr_pfs_ox_louvet", "Louvet 2005 alone (model input hr_pfs_ox_louvet)")):
    h, se_, lo_, hi_, ln_ = e("GEMOX", "PFS", key)
    r = next(r for r in rows if r["parameter"] == par)
    assert abs(float(r["value"]) - h) < 1e-4 and abs(float(r["se"]) - se_) < 1e-4, (par, r["value"], h, r["se"], se_)
    if "phase1_evidence_screen.py" not in r["source"]: r["source"] += "; reproduced in src/phase1_evidence_screen.py (DV-48)"
# ---- DV-49 (09.11.2026): AE set by the [DESIGN] rule >=5% grade 3-4 in any arm of the source RCTs (src/ae_screen_v4.py) ----
# Hand-foot syndrome (max 4.0%, Cunningham GEM-CAP) fails the rule -> removed (author decision 09.11.2026).
rows = [r for r in rows if not (r["parameter"] == "du_hfs" or r["parameter"].startswith("p_hfs_"))]
add("ae_screen_threshold", 0.05, "[DESIGN]", "grade 3-4 AEs with incidence >=5% in any arm of the source RCTs are modelled, except laboratory-only events without a valued health state, events overlapping a modelled AE, events with similar incidence across arms, and heterogeneous or unvalued categories (src/ae_screen_v4.py; Table S4a; author decisions 09.11.2026)", cat="setting", rid="A20")
NAF = "Nafees 2008 (HQLO 6:84) Table 2 p.7: UK general public, standard gamble, second-line NSCLC vignettes"
add("du_nv", -0.04802, "[PUB]", NAF + ": nausea and vomiting decrement", se="0.01618", dist="normal (bounded ≤0)", cat="utility", rid="B11")
for a_, lab_ in (("thromb", "thrombocytopenia"), ("anaem", "anaemia")):
    add(f"du_{a_}", -0.08973, "[ASSUMP]", f"grade 3-4 {lab_}: not valued by Nafees 2008; set equal to the Nafees 2008 neutropenia decrement (the other valued haematological toxicity); DSA from 0 to du_neut; PSA linked to du_neut",
        se="0.01543", lo="-0.08973", hi="0", dist="= du_neut (linked)", cat="utility", rid="B12")
C3 = "Cunningham 2009 Table 3"; P3 = "Poplin 2009 Table 3"; G3_ = "Colucci 2010 Table 3"
AE49 = [  # (ae, strategy key, value, label, source, low, high)
 ("thromb", "gem", 14 / 247, "[PUB]", f"{C3}, GEM arm: 14 of 247", "", ""),
 ("thromb", "cap", 28 / 251, "[PUB]", f"{C3}, GEM-CAP arm: 28 of 251", "", ""),
 ("thromb", "erl", 0.10, "[PUB]", "Moore 2007 (PA.3) Results p.1962: grade 3/4 thrombocytopenia 10% (erlotinib arm, n = 282)", "", ""),
 ("thromb", "ox", 0.11, "[PUB]", f"{P3}, GEMOX arm (n = 263): platelets grade 3 10% + grade 4 1%", "", ""),
 ("thromb", "gp", 29 / 186, "[PUB]", f"{G3_}, gemcitabine + cisplatin arm (n = 186): grade 3 22 + grade 4 7", "", ""),
 ("anaem", "gem", 14 / 247, "[PUB]", f"{C3}, GEM arm: 14 of 247", "", ""),
 ("anaem", "cap", 9 / 251, "[PUB]", f"{C3}, GEM-CAP arm: 9 of 251", "", ""),
 ("anaem", "erl", 14 / 247, "[ASSUMP]", "not reported in PA.3 (Moore 2007); Cunningham GEM-arm value used (PA.3: incidence of other adverse events similar in both arms); DSA 0 to 0.10 (highest modelled arm, Poplin 2009 GEM)", "0", "0.10"),
 ("anaem", "ox", 0.055, "[PUB]", f"{P3}, GEMOX arm: haemoglobin grade 3 5% + grade 4 '<1%' (coded 0.5%)", "", ""),
 ("anaem", "gp", 9 / 186, "[PUB]", f"{G3_}, gemcitabine + cisplatin arm: grade 3 9 of 186", "", ""),
 ("nv", "gem", 15 / 247, "[PUB] + [ASSUMP]", f"{C3}, GEM arm: nausea 15, vomiting 14 of 247; larger of the two used (overlap not reported)", "", ""),
 ("nv", "cap", 17 / 251, "[PUB] + [ASSUMP]", f"{C3}, GEM-CAP arm: nausea 17, vomiting 15 of 251; larger of the two used", "", ""),
 ("nv", "erl", 15 / 247, "[ASSUMP]", "not reported in PA.3 (Moore 2007); Cunningham GEM-arm value used (as for anaemia); DSA 0 to 0.16 (highest modelled arm, Poplin 2009 GEMOX)", "0", "0.16"),
 ("nv", "ox", 0.16, "[PUB]", f"{P3}, GEMOX arm: nausea and vomiting grade 3 15% + grade 4 1%", "", ""),
 ("nv", "gp", 5 / 186, "[PUB] + [ASSUMP]", f"{G3_}, gemcitabine + cisplatin arm: nausea 5, vomiting 5 of 186; larger of the two used", "", ""),
]
for a_, s_, val, lab_, src_, lo_, hi_ in AE49:
    add(f"p_{a_}_{s_}", val, lab_, src_ + " (double-extracted, extraction log X4-34 to X4-37)", lo=lo_, hi=hi_, dist="beta (n from trial)", cat="ae_incidence", rid="A20")
for r in rows:
    if r["parameter"] == "ae_duration_days":
        r["label"] = "[ASSUMP] informed by [PUB]"; r["source"] = "Nafees 2008 p.2: health states describe a three-week period; decrement applied for 21 days per event; DSA 7-28"
# ---- DV-51 to DV-55 (peer review, author decisions R0 of 29.11.2026) ----
POP = "Poplin 2009 Table 2 (No. of cycles received and off-treatment reason): mean duration on treatment"
add("tot_cap_days", 0.0, "[DESIGN]", "time-on-treatment cap in days applied to all strategies (0 = off: treatment until progression, base case as in the source trials); scenarios S5b and S5b2", cat="setting", rid="T1")
add("tot_mean_days_gem", 87.0, "[PUB]", POP + ", GEM arm 87 days (SD 94); double-extracted X4-38", cat="setting", rid="T2")
add("tot_mean_days_ox", 79.0, "[PUB]", POP + ", GEMOX arm 79 days (SD 88); double-extracted X4-38", cat="setting", rid="T2")
add("hein_tot_months_gp", 4.1, "[PUB]", "Heinemann 2006 Results (Treatment Administration): median duration of treatment 4.1 months GemCis; X4-39", cat="setting", rid="T2")
add("hein_tot_months_gem", 3.3, "[PUB]", "Heinemann 2006 Results (Treatment Administration): median duration of treatment 3.3 months Gem; X4-39", cat="setting", rid="T2")
add("tot_mean_days_gp", 87.0 * 4.1 / 3.3, "[DERIV] + [ASSUMP]", "GP mean time on treatment = Poplin GEM mean (87 days) x Heinemann GP/GEM ratio of median treatment duration (4.1/3.3) [ASSUMP: same ratio for mean]", cat="setting", rid="T2")
add("tot_mean_days_cap", 87.0, "[ASSUMP]", "GEM-CAP: time on treatment not published (Cunningham 2009); GEM value (Poplin 2009) used", cat="setting", rid="T2")
add("tot_mean_days_erl", 87.0, "[ASSUMP]", "GEM-ERL: time on treatment not published (PA.3); GEM value (Poplin 2009) used", cat="setting", rid="T2")
add("ox_schedule", 2.0, "[DESIGN]", "GEMOX schedule: 2 = KP RK-2023 option (b) GEM 1000 mg/m2 d1 + oxaliplatin 100 mg/m2 d2 every 2 weeks (Louvet 2005, Poplin 2009; base); 1 = option (a) every 4 weeks (scenario, efficacy equal [ASSUMP])", cat="setting", rid="C3b")
add("ox_a_gem_mg_m2", 1500.0, "[KZ-OFF]", "KP RK-2023 section 5.3, GEMOX option (a): gemcitabine 1500 mg/m2 d1 and d8 every 4 weeks (extraction log X4-18)", cat="cost_drug", rid="C3b")
add("ox_a_ox_mg_m2", 85.0, "[KZ-OFF]", "KP RK-2023 section 5.3, GEMOX option (a): oxaliplatin 85 mg/m2 d1 and d8 every 4 weeks (X4-18)", cat="cost_drug", rid="C3b")
add("ox_a_cycle_weeks", 4.0, "[KZ-OFF]", "KP RK-2023 GEMOX option (a): 4-week cycle, one admission d1-d8 per cycle [ASSUMP]", cat="cost_drug", rid="C3b")
for k_, lab_ in (("GEM", "GEM"), ("CAP", "GEM-CAP"), ("ERL", "GEM-ERL")):
    add(f"kzg_per_cycle_{k_}", 1.0, "[KZ-OFF] + [ASSUMP]", f"KZG R01A cases per {lab_} cycle (d1,8,15 in one admission); " + DOC_RULE + "; DSA 0.5-2", lo="0.5", hi="2", cat="resource", rid="C4")
ev2 = {(r["regimen"], r["endpoint"], r["estimate"]): r for r in csv.DictReader(open(D / "out/phase1_evidence_screen.csv"))}
def ev_add(name, reg, ep, est, src):
    r = ev2[(reg, ep, est)]; add(name, float(r["hr"]), "[PUB]" if "alone" in est and "derived" not in est else "[DERIV] from [PUB]", src, se=r["se"], lo=r["lo"], hi=r["hi"], dist="lognormal", cat="scenario", rid="G4")
ev_add("hr_os_gp_hein", "GP", "OS", "Heinemann 2006 alone", "Heinemann 2006 OS HR 0.80 (CI 0.59-1.08 from Colucci 2010 Fig 4); single-trial scenario (DV-54)")
ev_add("hr_pfs_gp_hein", "GP", "PFS", "Heinemann 2006 alone", "Heinemann 2006 PFS HR 0.75 (SE from log-rank P = .053); single-trial scenario (DV-54)")
ev_add("hr_os_gp_col", "GP", "OS", "Colucci 2010 alone", "Colucci 2010 OS HR 1.10 (0.89-1.35); single-trial scenario (DV-54)")
ev_add("hr_os_ox_louvet", "GEMOX", "OS", "Louvet 2005 ITT alone (single-trial scenario, DV-51)", "Louvet 2005 ITT OS HR 1.18 (0.94-1.51), GEM vs GEMOX, inverted; single-trial scenario (DV-54)")
ev_add("hr_os_ox_poplin", "GEMOX", "OS", "Poplin 2009 alone (single-trial scenario, DV-51)", "Poplin 2009 OS HR 0.88 (0.73-1.05); single-trial scenario (DV-54)")
ev_add("hr_pfs_ox_poplin", "GEMOX", "PFS", "Poplin 2009 alone (derived)", "Poplin 2009 PFS HR derived from stratified log-rank P = .10 and 485 events; single-trial scenario (DV-54)")
ev_add("hr_os_cap_pool3", "GEM-CAP", "OS", "pooled phase 3, 3 RCTs (Herrmann CI as published, Table 3)", "Fixed-effect pooling of Cunningham 2009, Herrmann 2007 and Lee 2017 (selection pool, Table 1); scenario (DV-54); PFS kept from Cunningham")
for r in rows:
    if r["parameter"] == "ae_cost_per_event":
        r["value"] = "90955.04"; r["label"] = "[KZ-OFF] + [ASSUMP]"; r["low"] = "90955.04"; r["high"] = "227378.83"
        r["source"] = "one R01A day-hospital case per grade 3-4 AE (Order No.76, Annex 6, row 1) [ASSUMP]: most events occur during the chemotherapy admission or are laboratory events (DV-55); DSA upper bound = R01A inpatient case 227,378.83; pre-reform scenario S1 uses R06A inpatient 167,046.88"
with open(D / "model/inputs.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)
print(len(rows), "rows")
