# Cost-Utility and Budget Impact of Gemcitabine-Based First-Line Chemotherapy for Advanced Pancreatic Cancer in Kazakhstan: A Registry-Informed Analysis — model code and data (v2.0.0)

Model code, inputs and outputs for the paper "Cost-Utility and Budget Impact of Gemcitabine-Based First-Line Chemotherapy for Advanced Pancreatic Cancer in Kazakhstan: A Registry-Informed Analysis". Version 2.0.0 supersedes v1.0.1, which analysed three strategies (GEM, GEM-CAP, GEM-ERL).

## Authors
- Sholpan Kaliyeva — ORCID https://orcid.org/0000-0003-1252-8657
- Zhazira Sultan (corresponding author) — ORCID https://orcid.org/0009-0000-5796-0115
- Nailya Kabildina — ORCID https://orcid.org/0000-0002-5616-1829
- Zhanna Syzdikova — ORCID https://orcid.org/0000-0001-7826-1647
- Riza Akhmediya — ORCID https://orcid.org/0009-0007-8559-7924

Affiliation (all authors): Karaganda Medical University named after Petr Pospelov, Karaganda, Kazakhstan.

## Objectives of the paper
1. Describe the gemcitabine-based regimens recorded at the first chemotherapy hospitalisation in the national registry of Kazakhstan (EROP).
2. Assess the cost-utility of five gemcitabine-based regimens from the national clinical protocol (GEM; GEM plus capecitabine, oxaliplatin, cisplatin or erlotinib) under the 2026 payment rules, and the robustness of the results.
3. Estimate the erlotinib price at which gemcitabine plus erlotinib becomes cost-effective.
4. Estimate the 5-year budget and health impact of aligning practice with phase 3 evidence.

## Reproduce
From the repository root:
```
sh run_all.sh
```
Run time: about 1 minute on a 2-core machine. The run regenerates `model/inputs.csv`, every CSV in `out/`, `tables/*.csv` and `figures/*.png`. `out/psa_samples.csv` is not included because of its size; it is regenerated from the seed (20260922).

## Where each table and figure comes from
| Item in the paper | Script | Output file(s) |
|---|---|---|
| Table 1 | `src/phase1_registry.py`, `src/phase1_evidence_screen.py`, `src/tables_v4.py` | `out/phase1_gem_regimens.csv`, `out/phase1_evidence_screen.csv`, `tables/Table1_selection.csv` |
| Table 2, Table S1 | `src/build_inputs_v4.py`, `src/tables_v4.py` | `model/inputs.csv`, `tables/Table2_inputs.csv`, `tables/TableS1_all_inputs.csv` |
| Table 3 | `model/analyses_v4.R`, `src/tables_v4.py` | `out/base_incremental.csv`, `out/psa_summary.csv`, `out/psa_at_thresholds.csv`, `tables/Table3_CUA.csv` |
| Table 4 | `model/analyses_v4.R`, `src/tables_v4.py` | `out/bia_summary.csv`, `out/bia_psa.csv`, `out/bia_scenarios.csv`, `tables/Table4_BIA.csv` |
| Figure 1 (CEAC/CEAF) | `src/figures_v4.py` | `out/psa_ceac_ceaf.csv`, `figures/Figure1_CEAC_CEAF.*` |
| Figure 2 (tornado) | `src/figures_v4.py` | `out/dsa_oneway.csv`, `figures/Figure2_tornado_GEMOX_vs_GEMCAP.*` |
| Table S2, S2b | `model/analyses_v4.R`, `src/tables_v4.py` | `out/scenarios.csv`, `tables/TableS2_scenarios.csv`, `tables/TableS2b_CUA_S3_dayhospital_perday.csv` |
| Table S3, S3a, S3b | `src/phase1_evidence_screen.py`, `src/tables_v4.py` | `out/phase1_evidence_screen.csv`, `data/trial_search_log_v4.csv`, `tables/TableS3b_guidelines.csv` |
| Table S4, S4a | `src/ae_screen_v4.py` | `out/ae_screen_v4.csv`, `out/ae_screen_summary_v4.csv` |
| Table S5 (technical verification) | `src/techver_v3.R`, `src/techver_v4.R` | `out/techver_v3_reproduction.csv`, `out/techver_v4_vs_v3.csv` |
| Table S6 (validation) | `model/analyses_v4.R` | `out/validation_registry.csv`, `out/validation_cases.csv`, `out/validation_trial.csv` |
| Table S7 (protocol deviations) | — | `data/protocol_deviations_methods.csv` |
| Table S8 (strength of conclusions) | `src/strength_table.py` | `tables/TableS8_strength.csv` |
| Figures S1–S8 | `src/figures_v4.py` | `figures/FigureS*.png` |

## Structure
- `model/psm.R` – partitioned survival model; `model/analyses_v4.R` – base case, deterministic sensitivity analysis, scenarios S1–S10, probabilistic analysis, erlotinib price threshold, breakevens, budget impact, validation; `model/inputs.csv` – every input with its source and source type.
- `src/` – input builder, registry and evidence summaries, adverse-event screening, tables, figures and checks.
- `data/` – published registry counts (Biniyazova et al. 2026, Sci Rep, Supplementary Table 6), chemotherapy scheme codes and official costs, published context values, survival-fit statistics of v1.0.1, trial search log, protocol deviations.
- `out/` – model outputs (CSV); `out/extraction_log_v4.csv` – double extraction of published numbers.
- `v3/` – inputs, code and reference output of the previously verified four-strategy model, used for technical verification.

## Software
R 4.3.3 (base R and `parallel` only); Python 3.13 with pandas, numpy, matplotlib and Pillow.

## Data
Registry data are published aggregate counts; no individual patient data are included. Prices and tariffs are taken from official orders of the Ministry of Health of the Republic of Kazakhstan; sources are listed in `model/inputs.csv`.

## Licence
MIT Licence (see `LICENSE`).

## Citation
See `CITATION.cff`. DOI: [10.5281/zenodo.24912753](https://doi.org/10.5281/zenodo.24912753)
