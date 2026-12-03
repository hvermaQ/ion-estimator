#!/usr/bin/env bash
# Experiment 11, the 2026-11-20 queue (5-hour budget): gen0 (finish), gen2, gen4, gen5, gen6, gen1 at d = 3-9
# (p_2q 2e-3), then gen3 at d = 7-15 with p_2q 4e-3 (the large distances; d = 7, 9 overlap the 2e-3 run).
# Saved counts are reused. Run from ion-estimator/.
set -euo pipefail
PY=${PY:-.venv-sims/bin/python}
GENS="0 2 4 5 6 1" sims/run_interval_all.sh
echo "=== gen3 large distances $(date)"
$PY -m sims.experiments.interval --noise gen3 --p 4e-3 --d 7 9 11 13 15 --quiet
echo TODAY DONE
