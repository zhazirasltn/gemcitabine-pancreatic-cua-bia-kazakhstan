"""Phase 1 (v4): descriptive statistics of first-line gemcitabine use, EROP (Biniyazova 2026 Sci Rep, Suppl. Table 6,
first hospitalisation 2016-2023). Shares of gemcitabine-containing regimens with Wilson 95% CIs; annual n = n / 8 years.
No inferential models. Inputs: data/erop_supp_table6_first_hosp.csv (transcribed; checked against printed percentages)."""
import csv, math, json
from pathlib import Path
D = Path(__file__).resolve().parents[1]; OUT = D / "out"; OUT.mkdir(exist_ok=True)
rows = list(csv.DictReader(open(D / "data/erop_supp_table6_first_hosp.csv")))
YEARS = 8                       # 2016-2023 [REG]
N_CHEMO_PRINTED = 2155          # Suppl. Table 6 total, first hospitalisation [REG]
Z = 1.959963984540054

def wilson(k, n):
    p = k / n; d = 1 + Z**2 / n; c = (p + Z**2 / (2 * n)) / d; h = Z * math.sqrt(p * (1 - p) / n + Z**2 / (4 * n**2)) / d
    return c - h, c + h

# --- checks against the printed table ---
tot = sum(int(r["frequency"]) for r in rows)
assert tot == N_CHEMO_PRINTED, tot
for r in rows: assert abs(round(100 * int(r["frequency"]) / N_CHEMO_PRINTED, 2) - float(r["percent_printed"])) < 0.006, r

# --- KP RK-2023 (Protocol No. 198, 14.12.2023), section 5.3, advanced disease: gemcitabine-based options ---
KPRK = {  # registry label -> (KP RK item, short name, track decision fields filled in Table 1 later)
    "Gemcitabine": ("Monotherapy 1", "GEM"),
    "Gemcitabine + Capecitabine": ("Combination 3", "GEM-CAP"),
    "Gemcitabine + Oxaliplatin": ("Combination 5", "GEMOX"),
    "Gemcitabine + Cisplatin": ("Combination 6", "GP"),
    "Gemcitabine + Fluorouracil": ("Combination 7", "GF (GEM+5-FU)"),
    "Gemcitabine + Docetaxel": ("Combination 8", "DG"),
    "Gemcitabine + Erlotinib": ("Combination 10", "GEM-ERL"),
}
# KP RK gemcitabine combinations with no exactly matching registry label (count 0):
KPRK_ZERO = [("Combination 2", "GEM+LV+5-FU", "Gemcitabine + Calcium folinate + Fluorouracil"),
             ("Combination 4", "GTX", "Gemcitabine + Docetaxel + Capecitabine")]

gem = [r for r in rows if "gemcitabine" in r["regimen"].lower()]
n_gem = sum(int(r["frequency"]) for r in gem)
out = []
for r in sorted(gem, key=lambda x: -int(x["frequency"])):
    k = int(r["frequency"]); lo, hi = wilson(k, n_gem); lo2, hi2 = wilson(k, N_CHEMO_PRINTED)
    item, short = KPRK.get(r["regimen"], ("not listed for adenocarcinoma", ""))
    out.append(dict(regimen=r["regimen"], short=short, kprk_item=item, n=k, annual=k / YEARS,
                    share_of_gem=k / n_gem, share_of_gem_lo=lo, share_of_gem_hi=hi,
                    share_of_all_chemo=k / N_CHEMO_PRINTED, share_of_all_chemo_lo=lo2, share_of_all_chemo_hi=hi2))
for item, short, lab in KPRK_ZERO:
    lo, hi = wilson(0, n_gem)
    out.append(dict(regimen=lab, short=short, kprk_item=item, n=0, annual=0, share_of_gem=0, share_of_gem_lo=lo, share_of_gem_hi=hi,
                    share_of_all_chemo=0, share_of_all_chemo_lo=0, share_of_all_chemo_hi=wilson(0, N_CHEMO_PRINTED)[1]))
with open(OUT / "phase1_gem_regimens.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)

# --- summary ---
def n_of(lbl): return next(int(r["frequency"]) for r in rows if r["regimen"] == lbl)
five = ["Gemcitabine", "Gemcitabine + Oxaliplatin", "Gemcitabine + Cisplatin", "Gemcitabine + Capecitabine", "Gemcitabine + Erlotinib"]
n5 = sum(n_of(x) for x in five)
kprk_listed = sum(n_of(x) for x in KPRK)
plat = sum(int(r["frequency"]) for r in gem if any(p in r["regimen"] for p in ("Oxaliplatin", "Cisplatin", "Carboplatin")))
evid = n_of("Gemcitabine + Capecitabine") + n_of("Gemcitabine + Erlotinib")
summ = [
    ("Patients with a chemotherapy regimen recorded at first hospitalisation, 2016-2023", N_CHEMO_PRINTED, ""),
    ("  of which gemcitabine-containing", n_gem, f"{n_gem / N_CHEMO_PRINTED:.4f} of all"),
    ("  of which non-gemcitabine", N_CHEMO_PRINTED - n_gem, ""),
    ("Gemcitabine-containing: regimen listed in KP RK-2023 for advanced disease", kprk_listed, f"{kprk_listed / n_gem:.4f}"),
    ("Gemcitabine-containing: regimen not listed in KP RK-2023", n_gem - kprk_listed, f"{(n_gem - kprk_listed) / n_gem:.4f}"),
    ("Gemcitabine + any platinum (oxaliplatin, cisplatin or carboplatin, any combination)", plat, f"{plat / n_gem:.4f}"),
    ("Gemcitabine + capecitabine or erlotinib (phase 3 OS evidence vs GEM)", evid, f"{evid / n_gem:.4f}"),
    ("Five modelled strategies (GEM, GEMOX, GP, GEM-CAP, GEM-ERL)", n5, f"{n5 / n_gem:.4f}"),
    ("Five modelled strategies, patients per year", n5 / YEARS, ""),
    ("Gemcitabine-containing, patients per year", n_gem / YEARS, ""),
    ("Years of observation", YEARS, ""),
]
with open(OUT / "phase1_summary.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["item", "value", "share"]); w.writerows(summ)
# mix used later by the BIA (five strategies, renormalised)
with open(OUT / "phase1_bia_mix.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["strategy", "n_registry", "share_of_five", "share_lo", "share_hi", "annual"])
    for lbl in five:
        k = n_of(lbl); lo, hi = wilson(k, n5); w.writerow([KPRK[lbl][1], k, k / n5, lo, hi, k / YEARS])
print(open(OUT / "phase1_summary.csv").read()); print(open(OUT / "phase1_bia_mix.csv").read())

# --- age and sex: only what is published (Biniyazova 2026 Sci Rep, Table 1-2; Suppl. Table 5) ---
AGE = ["<50", "50-59", "60-69", "70-79", ">=80"]
N_AGE = [495, 1195, 1870, 924, 144]          # Table 1, all hospitalised patients (N=4628)
CHEMO_FORM = [151, 370, 535, 175, 9]         # Table 2, treatment form 'Chemotherapy' at incident hospitalisation (N=1240)
CHEMO_INTENT = [101, 265, 378, 125, 4]       # Suppl. Table 5, chemotherapy with known intent (N=873)
MALE = [285, 689, 964, 440, 58]              # Table 1, male by age group (total 2436)
assert sum(N_AGE) == 4628 and sum(CHEMO_FORM) == 1240 and sum(CHEMO_INTENT) == 873 and sum(MALE) == 2436
with open(OUT / "phase1_age_sex.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["age_group", "n_hospitalised", "male", "male_share", "chemo_form_n", "chemo_form_share_of_age_group", "chemo_known_intent_n", "share_of_chemo_known_intent"])
    for a, n, m, c, k in zip(AGE, N_AGE, MALE, CHEMO_FORM, CHEMO_INTENT):
        w.writerow([a, n, m, m / n, c, c / n, k, k / sum(CHEMO_INTENT)])
    w.writerow(["total", sum(N_AGE), sum(MALE), sum(MALE) / sum(N_AGE), sum(CHEMO_FORM), sum(CHEMO_FORM) / sum(N_AGE), sum(CHEMO_INTENT), 1])
print(open(OUT / "phase1_age_sex.csv").read())
