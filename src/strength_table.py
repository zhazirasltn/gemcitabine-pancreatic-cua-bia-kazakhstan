"""Supplementary Table S8: strength of each conclusion, built only from existing out/*.csv (no new analyses).
Rating rule (stated in the table note): high = base case, DSA, all scenarios (including S3 and S5) and PSA point the same way;
moderate = base case and PSA agree but the conclusion changes in one scenario group; low = the conclusion changes with the case-counting
rule, the GEMOX schedule or time on treatment (more than one scenario group); uncertain = PSA 95% interval includes no effect or
probability of the stated direction between 0.2 and 0.8."""
import csv, pandas as pd
O = "./out"; T = "./tables"
rd = lambda f: pd.read_csv(f"{O}/{f}")
inp = pd.read_csv("./model/inputs.csv").set_index("parameter")["value"]; fx = inp["kzt_per_usd"]
inc = rd("base_incremental.csv").set_index("key"); dsa = rd("dsa_oneway.csv"); sc = rd("scenarios.csv"); sc = sc[sc.id != "Base"]
scm = sc; pa = rd("psa_at_thresholds.csv").set_index("threshold"); pi = rd("psa_incremental.csv").set_index("comparison")
pt = rd("price_threshold_erlotinib.csv"); ptb = pt[pt.analysis.str.startswith("Base")].set_index("threshold")
bs = rd("bia_summary.csv").set_index(rd("bia_summary.csv").world.str[0]); bp = rd("bia_psa.csv").set_index("world")
bsc = rd("bia_scenarios.csv"); bB = bsc[bsc.world.str.startswith("B.")]; bS = bB[(bB.scenario != "Base")]
ph = rd("phase1_summary.csv"); ph.index = ph["item"].str.strip()
f0 = lambda x: f"{x:,.0f}".replace("-", "−"); f1 = lambda x, d=1: f"{x:,.{d}f}".replace("-", "−")
n_sc = len(scm)   # all scenario analyses (rows of Table S2 except the base case)
LAB = {"gp_kzg_per_course": "KZG cases per GP cycle", "ox_kzg_per_course": "KZG cases per GEMOX cycle", "kzg_per_cycle_GEM": "KZG cases per GEM cycle",
       "kzg_per_cycle_CAP": "KZG cases per GEM-CAP cycle", "kzg_per_cycle_ERL": "KZG cases per GEM-ERL cycle", "hr_os_gp": "GP OS HR", "hr_pfs_gp": "GP PFS HR", "hr_os_cap": "GEM-CAP OS HR", "hr_pfs_cap": "GEM-CAP PFS HR", "hr_os_ox": "GEMOX OS HR", "hr_pfs_ox": "GEMOX PFS HR"}
def where(mask): 
    d = dsa.loc[mask, ["parameter", "side"]].drop_duplicates()
    return "; ".join(f"{'lower' if side == 'low' else 'upper'} {'95% limit' if p.startswith('hr_') else 'end of the range'} of the {LAB.get(p, p)}" for p, side in zip(d.parameter, d.side))
import re
def short(n):
    for k, v in (("administration day", "day hospital with one case per administration day (S3)"), ("registry hospitalisations", "registry-based case counts (S5a)"),
                 ("GEM-CAP and GEM-ERL as GEM", "trial-based time on treatment (S5b)"), ("modelled ratio to GEM", "trial-based time on treatment with GEM-CAP and GEM-ERL proportional (S5b2)"),
                 ("option (a)", "4-weekly GEMOX schedule (S5c)"), ("GEMOX OS HR at lower", "lower 95% limit of the GEMOX OS HR (S7)"),
                 ("GEM-CAP OS HR at lower", "lower 95% limit of the GEM-CAP OS HR (S7)")):
        if k in n: return v
    return n
grp = lambda i: re.match(r"S\d+", i).group(0)
def rate(dsa_change, groups, p_dir=None):
    """Rating rule (Appendix S6): uncertain if the PSA probability of the stated direction is 0.2-0.8; low if the conclusion changes
    in more than one scenario group; moderate if it changes in one scenario group or only in the DSA; high otherwise."""
    if p_dir is not None and 0.2 <= p_dir <= 0.8: return "Uncertain"
    if len(set(groups)) > 1: return "Low"
    if len(set(groups)) == 1 or dsa_change: return "Moderate"
    return "High"
be = rd("breakeven.csv").set_index("item")["value"]; be_gp = be.filter(like="GP is cost-effective vs GEM").iloc[0]
miss = pd.read_csv("./data/published_context.csv").set_index("key").loc["reg_missing_regimen_pct", "value"]
# GP
gp_sc = sc.loc[sc["optimal_0.75x (base)"] == "GP", "id"].tolist(); gp_dsa_opt = dsa.optimal == "GP"
gp_txt = (f"Base: {inc.loc['GP','status']}, ICER vs GEM US${f0(inc.loc['GP','icer_vs_gem_usd'])}/QALY. Scenarios: optimal at 0.75× in {len(gp_sc)} of {n_sc} scenario analyses. "
          f"PSA: P(optimal) ≤{f1(pa['P_GP'].max(),2)} at any threshold. DSA: optimal at 0.75× only at the {where(gp_dsa_opt)} "
          f"(breakeven: fewer than {f1(be_gp,2)} paid cases per GP cycle).")
# GEM-ERL
erl_sc = sc.loc[sc["optimal_0.75x (base)"] == "GEM-ERL", "id"].tolist(); erl_dsa = (dsa.optimal == "GEM-ERL").any()
# GEMOX
ox_front = sc.loc[sc.OX_status == "on frontier"]; ox_dsa = dsa.status_OX == "on frontier"
ox_txt = (f"Base: {inc.loc['OX','status']} by {inc.loc['OX','dominated_by']}. DSA: on the frontier in {int(ox_dsa.sum())} parameter settings ({where(ox_dsa)}). "
          f"Scenarios: on the frontier in {'; '.join(short(n) for n in ox_front.scenario)}; optimal at 0.75× in {'; '.join(short(n) for n in sc.loc[sc['optimal_0.75x (base)'] == 'GEMOX', 'scenario'])}. "
          f"PSA: P(GEMOX vs GEM-CAP cost-effective at 0.75×) = {f1(pi.loc['GEMOX vs GEM-CAP','P_cost_effective_base'],2)}.")
# GEM optimal at 0.75x
g_sc = sc.loc[sc["optimal_0.75x (base)"] != "GEM"]
g_txt = (f"Base: GEM optimal up to 1×. DSA: optimal strategy changes at the {where(dsa.optimal != 'GEM')}. Scenarios: other strategy optimal at 0.75× in "
         f"{'; '.join(short(n) for n in g_sc.scenario)}. PSA: P(GEM optimal) = {f1(pa.loc['0.75x (base)','P_GEM'],2)}; EVPI US${f0(pa.loc['0.75x (base)','evpi_patient_usd'])} per patient.")
# World B
bS_up = bS[bS.net_vs_A_kzt > 0]; b_groups = [re.search(r"\((S\d+)", n).group(1) for n in bS_up.scenario]
b_txt = (f"Base: KZT {f1(bs.loc['B','net_vs_A_kzt']/1e6)} million over 5 years. PSA: 95% interval {f1(bp.loc['B','net_lo']/1e6)} to {f1(bp.loc['B','net_hi']/1e6)}; "
         f"P(saving) = {f1(bp.loc['B','P_saving'],2)}. Scenarios: saving in {int((bS.net_vs_A_kzt < 0).sum())} of {len(bS)} budget impact scenarios; spending increases in "
         f"{'; '.join(short(n) for n in bS_up.scenario)}.")
cap15 = int((scm["optimal_1.5x"] == "GEM-CAP").sum())
rows = [
 ["GP is not cost-effective at the base threshold", gp_txt, rate(gp_dsa_opt.any(), [grp(i) for i in gp_sc]),
  "Pooled OS HR (wide CI; trials differ in direction); KP RK-2023 GP schedule differs from the trials; number of paid cases per GP cycle"],
 ["GEM-ERL is cost-effective only at a much lower erlotinib price",
  f"Base: ICER vs GEM-CAP US${f0(inc.loc['ERL','icer_usd'])}/QALY; optimal at 0.75× only at ≤{f1(ptb.loc['0.75x (base)','pct_ceiling_optimal'])}% of the ceiling price. DSA: optimal at 0.75× in {int((dsa.optimal == 'GEM-ERL').sum())} settings. Scenarios (incl. −50% price): optimal at 0.75× in {len(erl_sc)} of {n_sc}. PSA: P(optimal) at 0.75× = {f1(pa.loc['0.75x (base)','P_ERL'],2)}.",
  rate(erl_dsa, [grp(i) for i in erl_sc]), "Exact threshold price depends on the KZG tariff and the number of cycles (Appendix S7); direction unchanged"],
 ["GEMOX is less efficient than GEM-CAP under the 2-weekly schedule and one inpatient case per cycle", ox_txt,
  rate(ox_dsa.any(), [grp(i) for i in ox_front.id]), "GEMOX schedule (4-weekly protocol option); number of paid KZG cases (S3, S5a); GEMOX and GEM-CAP hazard ratios"],
 ["GEM is the optimal strategy at 0.75× GDP per capita", g_txt, rate((dsa.optimal != "GEM").any(), [grp(i) for i in g_sc.id]),
  "Time on treatment (GEM-CAP optimal when treatment duration follows the trials, S5b and S5b2); GEM-CAP OS hazard ratio; case-counting rule"],
 ["GEM-CAP is the optimal strategy at 1.5× GDP per capita",
  f"Base: GEM-CAP optimal. Scenarios: GEM-CAP optimal at 1.5× in {cap15} of {n_sc}. PSA: P(GEM-CAP optimal) = {f1(pa.loc['1.5x','P_CAP'],2)} (GEM {f1(pa.loc['1.5x','P_GEM'],2)}).",
  rate(False, [], pa.loc['1.5x','P_CAP']), "GEM-CAP OS and PFS hazard ratios; probability of being optimal between 0.2 and 0.8"],
 ["World B (GP to GEM and GEMOX to GEM-CAP) reduces spending", b_txt, rate(False, b_groups, bp.loc['B','P_saving']),
  "Case-counting rule (S3, S5a); registry coverage (×2 scales the effect)"],
 ["Health effect of world B",
  f"Base: {f1(bs.loc['B','qaly_vs_A'],2)} QALYs over 5 years; PSA 95% interval {f1(bp.loc['B','qaly_lo'])} to {f1(bp.loc['B','qaly_hi'])}; P(QALY gain) = {f1(bp.loc['B','P_qaly_gain'],2)}. Net health benefit positive in {f1(100*bp.loc['B','P_nhb_pos'],0)}% of iterations, driven by the saving.",
  rate(False, [], bp.loc['B','P_qaly_gain']), "Hazard ratios of GEMOX and GEM-CAP; no expected loss of health, but the direction of the QALY change is uncertain"],
 ["Platinum doublets are the most frequent gemcitabine combinations recorded at the first chemotherapy hospitalisation; capecitabine and erlotinib are rarely recorded",
  f"Registry: {f1(100*float(ph.loc['Gemcitabine + any platinum (oxaliplatin, cisplatin or carboplatin, any combination)','share']))}% of gemcitabine-treated patients received a platinum, {f1(100*float(ph.loc['Gemcitabine + capecitabine or erlotinib (phase 3 OS evidence vs GEM)','share']))}% capecitabine or erlotinib (EROP 2016–2023; Wilson CIs in Table 1).",
  "Moderate", f"Descriptive (not model-based); hospital registry only (oral drugs dispensed through outpatient provision not captured); chemotherapy type missing for {miss}%; first hospitalisation is not necessarily first line"],
]
H = ["Conclusion", "Evidence (base case, DSA, scenarios, PSA)", "Strength", "Main source of uncertainty"]
with open(f"{T}/TableS8_strength.csv", "w", newline="", encoding="utf-8") as fh: w = csv.writer(fh); w.writerow(H); w.writerows(rows)
for r in rows: print(r[0], "|", r[2]); print("   ", r[1])
