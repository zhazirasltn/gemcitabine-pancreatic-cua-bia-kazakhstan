"""Table 1 evidence column (v4): OS HR vs GEM for each gemcitabine combination listed in KP RK-2023, and the GP PFS HR.
Fixed-effect inverse-variance pooling on log HR (same method as v3 analysis/itc_gemox.py). Each source value carries its location."""
import math, csv
from pathlib import Path
OUT = Path(__file__).resolve().parents[1] / "out"
Z = 1.959963984540054
def from_ci(hr, lo, hi): return math.log(hr), (math.log(hi) - math.log(lo)) / (2 * Z)
def from_p(hr, p):        # SE from a two-sided P value (same approach as v3 for Poplin PFS)
    from statistics import NormalDist
    return math.log(hr), abs(math.log(hr)) / NormalDist().inv_cdf(1 - p / 2)
def pool(items):
    w = [1 / s**2 for _, s in items]; b = sum(x * wi for (x, _), wi in zip(items, w)) / sum(w); se = 1 / math.sqrt(sum(w))
    return b, se, math.erfc(abs(b / se) / math.sqrt(2))
def het(items):  # Cochran Q and I2 (%) for a fixed-effect pool (DV-47)
    if len(items) < 2: return "", ""
    w = [1 / s**2 for _, s in items]; b = sum(x * wi for (x, _), wi in zip(items, w)) / sum(w)
    q = sum(wi * (x - b) ** 2 for (x, _), wi in zip(items, w)); df = len(items) - 1
    return q, (max(0.0, (q - df) / q) * 100 if q > 0 else 0.0)
def hr(b, se): return math.exp(b), math.exp(b - Z * se), math.exp(b + Z * se)
rows = []
def add(regimen, endpoint, label, items, source, note=""):
    b, se, p = pool(items) if len(items) > 1 else (*items[0], math.erfc(abs(items[0][0] / items[0][1]) / math.sqrt(2)))
    h, lo, hi = hr(b, se); q, i2 = het(items)
    rows.append(dict(regimen=regimen, endpoint=endpoint, estimate=label, hr=h, lo=lo, hi=hi, lnhr=b, se=se, p=p,
                     ci_below_1=hi < 1, source=source, note=note, q=q, i2=i2, k=len(items)))
# ---- GP (gemcitabine + cisplatin) ----
heinemann_os_fig4 = (-0.223, 0.1543)            # Colucci 2010 Fig 4 (Heinemann row): log HR -0.223, SE 0.1543 -> 0.80 (0.59-1.08); Heinemann 2006 prints HR 0.80, P=.15, no CI
colucci_os_ci = from_ci(1.10, 0.89, 1.35)       # Colucci 2010 abstract, Results, Table 2: HR 1.10 (0.89-1.35)
colucci_os_fig4 = (0.0935, 0.106)               # Colucci 2010 Fig 4 (GIP row): log HR 0.0935, SE 0.106
heinemann_os_ci = from_ci(0.80, 0.59, 1.08)     # same CI as Fig 4 row
add("GP", "OS", "pooled (published CIs)", [heinemann_os_ci, colucci_os_ci], "Heinemann 2006 (CI from Colucci 2010 Fig 4); Colucci 2010 Table 2")
add("GP", "OS", "pooled (Fig 4 log HR/SE)", [heinemann_os_fig4, colucci_os_fig4], "Colucci 2010 Fig 4", "extraction pass 2")
add("GP", "OS", "Heinemann 2006 alone", [heinemann_os_ci], "Heinemann 2006 Table 4 (HR 0.80, P=.15)")
add("GP", "OS", "Colucci 2010 alone", [colucci_os_ci], "Colucci 2010 Table 2")
heinemann_pfs = from_p(0.75, 0.053)             # Heinemann 2006 abstract and Table 4: PFS HR 0.75, log-rank P=.053 (no CI printed) [DERIV SE]
colucci_pfs = from_ci(0.97, 0.80, 1.19)         # Colucci 2010 abstract / Results: PFS HR 0.97 (0.80-1.19)
add("GP", "PFS", "pooled", [heinemann_pfs, colucci_pfs], "Heinemann 2006 Table 4 (SE from P=.053); Colucci 2010 Results", "SE for Heinemann derived from P [DERIV]")
add("GP", "PFS", "Colucci 2010 alone", [colucci_pfs], "Colucci 2010 Results")
add("GP", "PFS", "Heinemann 2006 alone", [heinemann_pfs], "Heinemann 2006 Table 4")
# ---- GEM-CAP ----
cun = (-0.1525, 0.0875)                         # Cunningham 2009 Fig 4: exact log HR and SE (HR 0.86, 0.72-1.02)
herr_own = from_ci(0.87, 0.67, 1.10)            # Herrmann 2007 Table 3 (Cox): HR 0.87 (0.67-1.10), P=.230
herr_fig4 = from_ci(0.87, 0.69, 1.10)           # as plotted in Cunningham 2009 Fig 4 (used in v3)
lee = from_ci(0.82, 0.67, 1.01)                 # Lee 2017 Results 3.2: HR 0.82 (0.67-1.01), P=.06 (extraction log X4-26; DV-47)
add("GEM-CAP", "OS", "pooled phase 3, 3 RCTs (Herrmann CI as published, Table 3)", [cun, herr_own, lee], "Cunningham 2009 Fig 4; Herrmann 2007 Table 3; Lee 2017 Results 3.2", "selection (Table 1) from DV-47")
add("GEM-CAP", "OS", "pooled phase 3, 3 RCTs (Herrmann CI from Cunningham Fig 4)", [cun, herr_fig4, lee], "Cunningham 2009 Fig 4; Lee 2017 Results 3.2", "reference: same CI source for Herrmann as v3")
add("GEM-CAP", "OS", "Lee 2017 alone", [lee], "Lee 2017 Results 3.2: HR 0.82 (0.67-1.01), P=.06")
add("GEM-CAP", "OS", "pooled phase 3 (Herrmann CI as published, Table 3)", [cun, herr_own], "Cunningham 2009 Fig 4; Herrmann 2007 Table 3", "Table 1 up to DV-46 (2 RCTs)")
add("GEM-CAP", "OS", "pooled phase 3 (Herrmann CI from Cunningham Fig 4; v3)", [cun, herr_fig4], "Cunningham 2009 Fig 4", "v3 value")
rows.append(dict(regimen="GEM-CAP", endpoint="OS", estimate="published meta-analysis, 3 RCTs (incl. 1 phase 2)", hr=0.86, lo=0.75, hi=0.98, lnhr="", se="", p=0.02,
                 ci_below_1=True, source="Cunningham 2009 Fig 4 (Cunningham, Herrmann, Scheithauer)", note="[PUB]", q="", i2=0.0, k=3))
# ---- GEMOX (DV-43: Louvet intention-to-treat, n = 326) ----
louvet = from_ci(1 / 1.18, 1 / 1.51, 1 / 0.94)  # Louvet 2005 p.3512-3513, ITT: HR 1.18 (0.94-1.51), GEM vs GEMOX, inverted
louvet_pp = from_ci(1 / 1.20, 1 / 1.54, 1 / 0.95)  # per-protocol (n = 313): HR 1.20 (0.95-1.54); used in v3/v4 up to DV-42
poplin = from_ci(0.88, 0.73, 1.05)                # Poplin 2009 (as v3)
add("GEMOX", "OS", "pooled phase 3", [louvet, poplin], "Louvet 2005 ITT (inverted); Poplin 2009", "Louvet intention-to-treat (DV-43)")
add("GEMOX", "OS", "Louvet 2005 ITT alone (single-trial scenario, DV-51)", [louvet], "Louvet 2005 p.3512-3513 ITT: HR 1.18 (0.94-1.51), GEM vs GEMOX, inverted")
add("GEMOX", "OS", "Poplin 2009 alone (single-trial scenario, DV-51)", [poplin], "Poplin 2009 Results: HR 0.88 (0.73-1.05), GEMOX vs GEM")
add("GEMOX", "OS", "pooled phase 3 (Louvet per-protocol; superseded)", [louvet_pp, poplin], "Louvet 2005 per-protocol (inverted); Poplin 2009", "v3 to DV-42")
# GEMOX PFS (moved from claude/v3/analysis/itc_gemox.py, DV-48): Louvet per-protocol (only population reported) + Poplin derived from P
louvet_pfs = from_ci(1 / 1.287, 1 / 1.688, 1 / 1.014)  # Louvet 2005: PFS HR 1.287 (1.014-1.688), GEM vs GEMOX, per-protocol -> inverted
_ev_pop = 245 + 240                                    # Poplin 2009 Fig 3: PFS failures GEM 245, GEMOX 240
_se_pop = 2 / math.sqrt(_ev_pop)                       # SE of log HR from the number of events (log-rank approximation) [DERIV]
poplin_pfs = (-1.6448536269514722 * _se_pop, _se_pop)  # stratified log-rank P = .10 (two-sided) -> |z| = 1.645; direction from medians 2.7 vs 2.6 mo [DERIV]
add("GEMOX", "PFS", "pooled phase 3 (model input hr_pfs_ox)", [louvet_pfs, poplin_pfs], "Louvet 2005 (per-protocol, inverted); Poplin 2009 (from P = .10 and 485 events)", "as v3 itc_gemox.py; model input")
add("GEMOX", "PFS", "Louvet 2005 alone (model input hr_pfs_ox_louvet)", [louvet_pfs], "Louvet 2005: PFS HR 1.287 (1.014-1.688), per-protocol, inverted")
add("GEMOX", "PFS", "Poplin 2009 alone (derived)", [poplin_pfs], "Poplin 2009 Fig 3 (485 events) and stratified log-rank P = .10", "[DERIV]")
# ---- GEM-ERL ----
add("GEM-ERL", "OS", "PA.3 all doses", [from_ci(0.82, 0.69, 0.99)], "Moore 2007 abstract, Fig 1A: HR 0.82 (0.69-0.99), P=.038")
add("GEM-ERL", "OS", "PA.3 100-mg cohort (model base case)", [from_ci(0.81, 0.67, 0.98)], "Moore 2007 Fig 1C: HR 0.81 (0.67-0.98), P=.03")
# ---- GF (bolus 5-FU), E2297 ----
rows.append(dict(regimen="GF (GEM+5-FU)", endpoint="OS", estimate="E2297: HR not reported", hr="", lo="", hi="", lnhr="", se="", p=0.09, ci_below_1=False,
                 source="Berlin 2002 abstract: median 6.7 v 5.4 mo, P=.09", note="no significant OS gain", q="", i2="", k=1))
with open(OUT / "phase1_evidence_screen.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
for r in rows:
    s = f"{r['hr']:.3f} ({r['lo']:.3f}-{r['hi']:.3f})" if r["hr"] != "" else "—"
    print(f"{r['regimen']:14s} {r['endpoint']:4s} {r['estimate'][:52]:52s} {s:22s} p={r['p']:.3f}  CI<1={r['ci_below_1']}")
