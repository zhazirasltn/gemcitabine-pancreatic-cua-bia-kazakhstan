"""Figures (v4). All data from out/*.csv. 300 dpi PNG + PDF. Fixed colour and line style per strategy (palette validated with the dataviz
validator: worst adjacent CVD dE 9.1); identity never by colour alone (direct labels + line styles)."""
import csv, math
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.patches import FancyBboxPatch
D = Path(__file__).resolve().parents[1]; O = D / "out"; F = D / "figures"; F.mkdir(exist_ok=True)
rd = lambda f: list(csv.DictReader(open(O / f, encoding="utf-8")))
inp = {r["parameter"]: r for r in csv.DictReader(open(D / "model/inputs.csv", encoding="utf-8"))}
plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#52514e", "axes.labelcolor": "#0b0b0b", "xtick.color": "#52514e", "ytick.color": "#52514e",
                     "axes.grid": True, "grid.color": "#e6e5e0", "grid.linewidth": 0.6, "axes.axisbelow": True, "pdf.fonttype": 42})
INK, MUTED = "#0b0b0b", "#52514e"
KEYS = ["GEM", "CAP", "OX", "GP", "ERL"]
NAME = {"GEM": "GEM", "CAP": "GEM-CAP", "OX": "GEMOX", "GP": "GP", "ERL": "GEM-ERL"}
COL = {"GEM": "#2a78d6", "CAP": "#eb6834", "OX": "#1baf7a", "GP": "#eda100", "ERL": "#e87ba4"}
LS = {"GEM": "-", "CAP": "--", "OX": "-.", "GP": ":", "ERL": (0, (5, 1, 1, 1, 1, 1))}
MM = 1 / 25.4
def save(fig, name):
    for ext in ("png", "pdf"): fig.savefig(F / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

# ---------- Figure 1: CEAC + CEAF (rule 1) ; Figure S8: rule 2 ----------
def ceac(file, name, title_rule):
    rows = rd(file); x = [float(r["gdp_multiple"]) for r in rows]
    fig, ax = plt.subplots(figsize=(174 * MM, 95 * MM))
    for k in KEYS:
        y = [float(r["P_" + k]) for r in rows]
        ax.plot(x, y, color=COL[k], ls=LS[k], lw=1.6, label=NAME[k])
    # CEAF: strategy with highest expected net benefit, drawn as a thick band under the curve it follows
    for i in range(len(x) - 1):
        k = next(kk for kk in KEYS if NAME[kk] == rows[i]["ceaf"])
        ax.plot(x[i:i + 2], [float(rows[i]["ceaf_prob"]), float(rows[i + 1]["P_" + k])], color=COL[k], lw=5, alpha=0.28, solid_capstyle="butt")
    for lab, m in [("0.75× (base)", 0.75), ("1.5×", 1.5), ("3×", 3.0)]:
        ax.axvline(m, color=MUTED, lw=0.7, ls=(0, (2, 2))); ax.text(m + 0.04, 1.02, lab, color=MUTED, fontsize=7, va="bottom")
    ax.set_xlim(0, 5); ax.set_ylim(0, 1.0); ax.set_xlabel("Willingness to pay (multiples of GDP per capita; 1× = US$" + f"{float(inp['gdp_pc_usd']['value']):,.0f}" + " per QALY)")
    ax.set_ylabel("Probability cost-effective")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, title=f"Strategy\n({title_rule})", title_fontsize=7, handlelength=3)
    ax.text(0.01, -0.22, "Lines: cost-effectiveness acceptability curves (5,000 PSA iterations). Shaded band: acceptability frontier (strategy with the highest expected net benefit).",
            transform=ax.transAxes, fontsize=6.5, color=MUTED)
    save(fig, name)
ceac("psa_ceac_ceaf.csv", "Figure1_CEAC_CEAF", "one R01A inpatient case per cycle")
ceac("psa_ceac_ceaf_case_rule2.csv", "FigureS8_CEAC_CEAF_rule2", "S3: day hospital, one R01A\ncase per administration day")

# ---------- Tornado ----------
LAB = {"ox_kzg_per_course": "Paid R01A cases per GEMOX cycle (0.5–2)", "gp_kzg_per_course": "Paid R01A cases per GP cycle (0.5–2)",
       "kzg_per_cycle_GEM": "Paid R01A cases per GEM cycle (0.5–2)", "kzg_per_cycle_CAP": "Paid R01A cases per GEM-CAP cycle (0.5–2)", "kzg_per_cycle_ERL": "Paid R01A cases per GEM-ERL cycle (0.5–2)",
       "hr_os_cap": "OS HR, GEM-CAP vs GEM", "hr_pfs_cap": "PFS HR, GEM-CAP vs GEM", "hr_os_ox": "OS HR, GEMOX vs GEM", "hr_pfs_ox": "PFS HR, GEMOX vs GEM",
       "hr_os_gp": "OS HR, GP vs GEM", "hr_pfs_gp": "PFS HR, GP vs GEM", "hr_os_erl": "OS HR, GEM-ERL vs GEM", "hr_pfs_erl": "PFS HR, GEM-ERL vs GEM",
       "c_case_r01a": "R01A inpatient tariff (±20%)", "gem_induction_cases": "R01A cases in GEM induction (1–2)", "oral_dispense_cases": "Extra R01A day case per cycle for tablets (0–1)", "c_2l_course": "Second-line course cost (±50%)", "ae_cost_per_event": "Adverse-event cost (R01A day to +50% of inpatient)",
       "u_pf": "Utility, progression-free", "u_pd": "Utility, progressed", "bsa": "Body surface area (1.5–2.0 m²)", "rdi": "Relative dose intensity (0.8–1.0)",
       "price_cap500": "Capecitabine price (80–100%)", "price_ox50": "Oxaliplatin price (80–100%)", "cap_mg_m2_bid": "Capecitabine dose (830–880 mg/m²)",
       "ox_mg_m2": "Oxaliplatin dose (85–100 mg/m²)", "disc_cost": "Discount rate, costs (0–5%)", "disc_qaly": "Discount rate, QALYs (0–5%)",
       "kzt_per_usd": "Exchange rate (KZT 448–521 per US$)", "ct_interval_weeks": "CT interval (8–12 weeks)", "p_second_line": "Proportion with second line (0.15–0.45)",
       "n_kzg_second_line": "Second-line courses (1–6)", "terminal_beddays": "Terminal bed-days (0–20)", "c_pall_bedday": "Palliative bed-day tariff (±20%)",
       "pfs_gengamma_theta1": "Baseline PFS curve, location", "pfs_gengamma_theta2": "Baseline PFS curve, scale", "pfs_gengamma_theta3": "Baseline PFS curve, shape",
       "os_gengamma_theta1": "Baseline OS curve, location", "os_gengamma_theta2": "Baseline OS curve, scale", "os_gengamma_theta3": "Baseline OS curve, shape",
       "ae_duration_days": "Adverse-event duration (7–28 days)", "n_onc_per_cycle": "Oncologist visits per cycle", "pd_mobile_visits_week": "Palliative team visits per week"}
def tornado(col, name, title, n=12):
    rows = rd("dsa_oneway.csv"); base = None
    d = {}
    for r in rows: d.setdefault(r["parameter"], {})[r["side"]] = (float(r[col]) / 1e6, r["value"])
    # base INMB from pairwise output at 0.75x
    a, b = col.replace("INMB_", "").split("_vs_")
    pw = next(r for r in rd("base_pairwise.csv") if r["comparison"] == f"{NAME[a]} vs {NAME[b]}"); base = float(pw["INMB_base"]) / 1e6
    items = sorted(d.items(), key=lambda kv: -abs(kv[1]["high"][0] - kv[1]["low"][0]))[:n][::-1]
    fig, ax = plt.subplots(figsize=(174 * MM, (24 + 7 * n) * MM))
    for i, (p, v) in enumerate(items):
        lo, hi = v["low"][0], v["high"][0]
        for val, c in ((lo, "#bdbdbd"), (hi, "#4d4d4d")):
            ax.barh(i, val - base, left=base, height=0.62, color=c, edgecolor="white", linewidth=1)
        ax.text(min(lo, hi) - 0.02 * abs(base or 1), i, f"{min(lo, hi):.2f}", va="center", ha="right", fontsize=6.5, color=MUTED)
        ax.text(max(lo, hi) + 0.02 * abs(base or 1), i, f"{max(lo, hi):.2f}", va="center", ha="left", fontsize=6.5, color=MUTED)
    ax.axvline(base, color=INK, lw=0.9); ax.axvline(0, color=MUTED, lw=0.8, ls=(0, (2, 2)))
    ax.set_yticks(range(len(items))); ax.set_yticklabels([LAB.get(p, p) for p, _ in items]); ax.grid(axis="y", visible=False)
    ax.set_xlabel(f"Incremental net monetary benefit, {title}, KZT million (0.75× GDP per capita)")
    ax.text(base - 0.01, len(items) - 0.2, f"base {base:.2f}", ha="right", va="bottom", fontsize=6.5, color=INK)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color="#bdbdbd", label="Low value of parameter"), Patch(color="#4d4d4d", label="High value of parameter")],
              loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, frameon=False, fontsize=7)
    save(fig, name)
tornado("INMB_OX_vs_CAP", "Figure2_tornado_GEMOX_vs_GEMCAP", "GEMOX vs GEM-CAP")
tornado("INMB_CAP_vs_GEM", "FigureS3_tornado_GEMCAP_vs_GEM", "GEM-CAP vs GEM")

# ---------- Figure S1: selection flow ----------
reg = {r["short"]: r for r in rd("phase1_gem_regimens.csv") if r["short"]}
summ = {r["item"].strip(): r for r in rd("phase1_summary.csv")}
n_gem = int(summ["of which gemcitabine-containing"]["value"])
fig, ax = plt.subplots(figsize=(174 * MM, 105 * MM)); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
def box(x, y, w, h, txt, fc="#f4f3ef", ec=MUTED, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6,rounding_size=1.2", fc=fc, ec=ec, lw=0.8))
    ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=6.8, color=INK, weight="bold" if bold else "normal", wrap=True)
def arrow(x1, y1, x2, y2, lab=None):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.8))
    if lab: ax.text((x1 + x2) / 2 + 0.8, (y1 + y2) / 2, lab, fontsize=6.3, color=MUTED, ha="left", va="center")
box(18, 86, 64, 10, "KP RK-2023 (Protocol No. 198), §5.3: gemcitabine monotherapy\nand 8 gemcitabine combinations for advanced disease", bold=True)
box(14, 60, 34, 15, "Track A — phase 3 OS gain\nRCT vs GEM with an OS gain\n(significant, or pooled 95% CI < 1)")
box(54, 60, 44, 15, f"Track B — practice use\n≥5% of first hospitalisations with a\ngemcitabine-containing regimen\n(EROP 2016–2023, n = {n_gem:,})")
arrow(40, 86, 31, 75.5); arrow(60, 86, 76, 75.5)
st = [("GEM", "GEM (reference)"), ("GEM-CAP", "GEM-CAP"), ("GEM-ERL", "GEM-ERL"), ("GEMOX", "GEMOX"), ("GP", "GP")]
xs = [2, 21.5, 41, 60.5, 80]
for (k, lab), x in zip(st, xs):
    r = reg[k]; box(x, 26, 18, 11, f"{lab}\nn = {r['n']} ({100 * float(r['share_of_gem']):.1f}%)", fc="#ffffff", ec=COL[{v: kk for kk, v in NAME.items()}[k]])
for x in (21.5, 41): arrow(31, 60, x + 9, 37.5)   # GEMOX: track A not met (DV-43)
for x in (60.5, 80): arrow(76, 60, x + 9, 37.5)
ax.plot([18, 8, 8], [91, 91, 50], color=MUTED, lw=0.8); arrow(8, 50, 8, 37.5, "reference")
excl = [("GF (GEM+5-FU)", "GEM + 5-FU"), ("DG", "Docetaxel + GEM"), ("GTX", "GTX"), ("GEM+LV+5-FU", "GEM + LV + 5-FU")]
txt = "Not selected (neither track): " + "; ".join(f"{lab} n = {reg[k]['n']}" for k, lab in excl)
carbo = next(r for r in rd("phase1_gem_regimens.csv") if r["regimen"] == "Gemcitabine + Carboplatin")
ax.text(50, 14, txt, ha="center", fontsize=6.6, color=MUTED)
ax.text(50, 8, f"Not in KP RK for adenocarcinoma: GEM + carboplatin n = {carbo['n']}; other gemcitabine combinations n = {sum(int(r['n']) for r in rd('phase1_gem_regimens.csv') if r['kprk_item'].startswith('not listed')) - int(carbo['n'])}",
        ha="center", fontsize=6.6, color=MUTED)
ax.text(50, 2, "Percentages: share of first hospitalisations with a gemcitabine-containing regimen (EROP, Biniyazova 2026, Suppl. Table 6).", ha="center", fontsize=6.3, color=MUTED)
save(fig, "FigureS1_selection_flow")

# ---------- Figure S2: forest plot of pooled OS HRs ----------
ev = rd("phase1_evidence_screen.csv")
def g(reg_, est): r = next(r for r in ev if r["regimen"] == reg_ and r["endpoint"] == "OS" and r["estimate"] == est); return float(r["hr"]), float(r["lo"]), float(r["hi"])
Z = 1.959963984540054
def ci(h, lo, hi): return h, lo, hi
rows_f = [("GEM-CAP", "Cunningham 2009", ci(math.exp(-0.1525), math.exp(-0.1525 - Z * 0.0875), math.exp(-0.1525 + Z * 0.0875)), False),
          ("GEM-CAP", "Herrmann 2007", (0.87, 0.67, 1.10), False), ("GEM-CAP", "Lee 2017", (0.82, 0.67, 1.01), False),   # DV-47
          ("GEM-CAP", "Pooled", g("GEM-CAP", "pooled phase 3, 3 RCTs (Herrmann CI as published, Table 3)"), True),
          ("GEMOX", "Louvet 2005 ITT (inverted)", (1 / 1.18, 1 / 1.51, 1 / 0.94), False), ("GEMOX", "Poplin 2009", (0.88, 0.73, 1.05), False), ("GEMOX", "Pooled", g("GEMOX", "pooled phase 3"), True),
          ("GP", "Heinemann 2006", g("GP", "Heinemann 2006 alone"), False), ("GP", "Colucci 2010", (1.10, 0.89, 1.35), False), ("GP", "Pooled", g("GP", "pooled (published CIs)"), True),
          ("GEM-ERL", "Moore 2007 (all doses)", (0.82, 0.69, 0.99), True)]
fig, ax = plt.subplots(figsize=(174 * MM, 108 * MM)); y = len(rows_f)
lab_y = []
for reg_, study, (h, lo, hi), pooled in rows_f:
    c = COL[{v: kk for kk, v in NAME.items()}[reg_]]
    ax.plot([lo, hi], [y, y], color=c, lw=1.4)
    ax.plot(h, y, marker="D" if pooled else "s", ms=6 if pooled else 4.5, color=c, mec="white", mew=0.8)
    ax.text(1.62, y, (f"{h:.3f} ({lo:.3f}–{hi:.3f})" if (reg_ == "GEMOX" and pooled) else f"{h:.2f} ({lo:.2f}–{hi:.{3 if 0.995 < hi < 1 else 2}f})"), va="center", fontsize=7, color=INK)
    lab_y.append((y, f"{reg_}: {study}", pooled)); y -= 1
ax.axvline(1, color=MUTED, lw=0.8); ax.set_xscale("log"); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_xlim(0.5, 1.6); ax.set_xticks([0.5, 0.7, 1.0, 1.4]); ax.set_xticklabels(["0.5", "0.7", "1.0", "1.4"])
ax.set_yticks([v for v, _, _ in lab_y]); ax.set_yticklabels([t for _, t, _ in lab_y]); ax.grid(axis="y", visible=False)
for t, (_, _, pooled) in zip(ax.get_yticklabels(), lab_y): t.set_weight("bold" if pooled else "normal")
ax.set_xlabel("Overall-survival hazard ratio vs gemcitabine (log scale; <1 favours the combination)")
ax.text(1.62, len(rows_f) + 0.9, "HR (95% CI)", fontsize=7, weight="bold")
save(fig, "FigureS2_forest_OS")

# ---------- Figure S4: cost-effectiveness plane (PSA), small multiples vs GEM ----------
R = rd("psa_results.csv"); lam = float(inp["thr_usd_base"]["value"]) * float(inp["kzt_per_usd"]["value"])
fig, axs = plt.subplots(2, 2, figsize=(174 * MM, 140 * MM), sharex=True, sharey=True)
for ax, k in zip(axs.flat, ["CAP", "OX", "GP", "ERL"]):
    dq = [float(r["qaly_" + k]) - float(r["qaly_GEM"]) for r in R]; dc = [(float(r["cost_" + k]) - float(r["cost_GEM"])) / 1e6 for r in R]
    ax.scatter(dq, dc, s=2, color=COL[k], alpha=0.25, linewidths=0)
    ax.scatter([sum(dq) / len(dq)], [sum(dc) / len(dc)], s=30, color=COL[k], edgecolor="white", linewidth=1.5, zorder=3)
    xx = [-0.25, 0.35]; ax.plot(xx, [lam * x / 1e6 for x in xx], color=MUTED, lw=0.8, ls=(0, (3, 2)))
    ax.axhline(0, color=MUTED, lw=0.6); ax.axvline(0, color=MUTED, lw=0.6); ax.set_title(f"{NAME[k]} vs GEM", fontsize=8, loc="left")
axs[0, 0].set_xlim(-0.25, 0.35); axs[0, 0].set_ylim(-1.5, 6)
for ax in axs[1]: ax.set_xlabel("Incremental QALYs")
for ax in axs[:, 0]: ax.set_ylabel("Incremental cost, KZT million")
fig.text(0.01, -0.01, "Dots: 5,000 PSA iterations (base case); large dot: mean. Dashed line: 0.75× GDP per capita.", fontsize=6.5, color=MUTED)
save(fig, "FigureS4_CE_plane")

# ---------- Figure S5: modelled OS vs registry ----------
vc = rd("validation_curves.csv"); val = rd("validation_registry.csv")
yrs = [float(r["years"]) for r in vc]
fig, ax = plt.subplots(figsize=(174 * MM, 90 * MM))
for col, lab, c, ls in [("GEM", "Model: GEM (trial-based baseline)", COL["GEM"], "-"), ("mix", "Model: current-practice mix", "#4a3aa7", "--"), ("mix_realworld", "Model: current-practice mix, real-world scenario (S10)", MUTED, ":")]:
    ax.plot(yrs, [float(r[col]) for r in vc], color=c, ls=ls, lw=1.6, label=lab)
for r, mk in zip(val[3:], ["o", "s"]):
    ax.plot([float(r["median_os_years"])], [0.5], marker=mk, color=INK, ms=6, ls="none", label=f"{r['source']}: median")
    ax.plot([5], [float(r["os_5y"])], marker=mk, color=INK, ms=6, mfc="white", ls="none", label=f"{r['source']}: 5-year survival")
ax.set_xlim(0, 5.1); ax.set_ylim(0, 1); ax.set_xlabel("Years from start of first-line treatment"); ax.set_ylabel("Overall survival")
ax.legend(frameon=False, fontsize=6.5, loc="upper right")
save(fig, "FigureS5_survival_vs_registry")

# ---------- Figure S6: erlotinib price threshold ----------
pt = rd("price_threshold_erlotinib.csv"); ceil_ = float(inp["price_erl100"]["value"])
fig, ax = plt.subplots(figsize=(174 * MM, 85 * MM)); mult = {"0.58x": 0.58, "0.75x (base)": 0.75, "1x": 1, "1.5x": 1.5, "3x": 3}
for an, c, ls in [("Base (R01A + drugs)", COL["ERL"], "-"), ("Pre-reform (G01C)", MUTED, "--")]:
    rr = [r for r in pt if r["analysis"] == an]; xs_ = [mult[r["threshold"]] for r in rr]; ys = [max(0, float(r["price_optimal"])) for r in rr]
    ax.plot(xs_, ys, color=c, ls=ls, marker="o", ms=4, lw=1.6, label=f"{an}: price at which GEM-ERL becomes optimal")
    for x_, y_, r in zip(xs_, ys, rr): ax.text(x_, y_ + 150, f"{y_:,.0f}" if float(r["price_optimal"]) > 0 else "none", fontsize=6.5, ha="center", color=MUTED)
ax.axhline(ceil_, color=INK, lw=0.8, ls=(0, (2, 2))); ax.text(0.6, ceil_ + 150, f"Ceiling price {ceil_:,.2f} KZT per 100-mg tablet", fontsize=6.5, color=INK)
ax.set_xlabel("Threshold (multiples of GDP per capita)"); ax.set_ylabel("Erlotinib price, KZT per 100-mg tablet"); ax.set_ylim(0, ceil_ * 1.12); ax.legend(frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(0.02, 0.86))
save(fig, "FigureS6_erlotinib_price_threshold")

# ---------- Figure S7: BIA net budget by year ----------
nb = rd("bia_net_by_year.csv")
fig, ax = plt.subplots(figsize=(174 * MM, 80 * MM)); cw = {"B": "#4a3aa7", "C": COL["GP"], "D": COL["OX"]}; off = {"B": -0.27, "C": 0, "D": 0.27}
for w in ("B", "C", "D"):
    rr = [r for r in nb if r["world"].startswith(w)]
    ax.bar([int(r["year"]) + off[w] for r in rr], [float(r["net_kzt"]) / 1e6 for r in rr], width=0.25, color=cw[w], edgecolor="white", linewidth=1, label=rr[0]["world"])
ax.axhline(0, color=MUTED, lw=0.8); ax.set_xlabel("Year"); ax.set_ylabel("Net budget vs current practice, KZT million"); ax.legend(frameon=False, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1)
save(fig, "FigureS7_BIA_by_year")
print(sorted(p.name for p in F.iterdir() if p.suffix == ".png"))
