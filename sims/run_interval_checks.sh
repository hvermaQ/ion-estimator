#!/usr/bin/env bash
# Experiment 11 checks (decision 70e): after sims/run_interval.sh.
#  1. scaling: the reduced grid at gen3 with p_2q = 1e-3 instead of 2e-3 (tau* in seconds should not move);
#  2. transfer: the reduced grid at gen0 and gen6 (does the gen3 law carry over?).
# Each writes a new configs/fits/interval_<noise>_<time>.yaml. Run from ion-estimator/.
set -euo pipefail
PY=${PY:-.venv-sims/bin/python}
$PY -m sims.experiments.interval --noise gen3 --p 1e-3 --quick --d 3 5 --quiet
$PY -m sims.experiments.interval --noise gen0 --quick --d 3 5 7 --quiet
$PY -m sims.experiments.interval --noise gen6 --quick --d 3 5 7 --quiet
echo DONE
