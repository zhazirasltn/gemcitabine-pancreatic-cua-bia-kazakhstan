#!/bin/sh
# Reproduce every output of the paper from the repository root: sh run_all.sh
set -e
python3 src/phase1_registry.py
python3 src/phase1_evidence_screen.py
python3 src/ae_screen_v4.py
python3 src/build_inputs_v4.py
Rscript model/analyses_v4.R
for s in src/techver_v3.R src/techver_v4.R src/check_xt_costs.R src/dsa_gemox_neuropathy.R src/erl_threshold_decomp.R src/check_hfs.R; do Rscript "$s"; done
python3 src/tables_v4.py
python3 src/strength_table.py
python3 src/figures_v4.py
echo "done"
