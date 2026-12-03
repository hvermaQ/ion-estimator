#!/usr/bin/env bash
# Experiment 11 (decision 70): the reference grid at gen3, d = 3, 5, 7 first, then d = 9, then one fit
# file over all four distances (the last step reads the saved counts, no sampling). Each step writes a new
# configs/fits/interval_gen3_<time>.yaml. Run from ion-estimator/.
set -euo pipefail
PY=${PY:-.venv-sims/bin/python}
NOISE=${NOISE:-gen3}
$PY -m sims.experiments.interval --noise "$NOISE" --d 3 5 7 --quiet
$PY -m sims.experiments.interval --noise "$NOISE" --d 9 --quiet
$PY -m sims.experiments.interval --noise "$NOISE" --d 3 5 7 9 --analyse-only --quiet
echo DONE
