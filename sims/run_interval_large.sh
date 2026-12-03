#!/usr/bin/env bash
# Experiment 11 (decision 70) at large distances: d = 7-15 with p_2q 4e-3 for every generation, gen3 first
# (its d = 7, 9 overlap with the 2e-3 run is checked before the rest). At 2e-3 the d = 15 failures are too
# rare to count; d = 7, 9 at both rates test that the per-round ratio carries across rates (decision 70, D5).
#
# Per generation: d = 7, 9, 11, then 13, then 15 (circuits are built at the start of each step, so a stop
# loses at most one step's build), then one fit file over d = 7-15 from the saved counts. Saved counts are
# reused (sinter resumes from sims/results/interval_<gen>_p0.004_pymatching.csv); every step writes a new
# configs/fits/interval_<gen>_<time>.yaml.
#
# Keeps the Mac awake while it runs (caffeinate, ends with the script); refuses to start if another interval
# run is alive; stopping the script stops its workers too. Expect ~1.5-2 h per generation, ~12 h for all.
# Run from ion-estimator/:   GENS="3 0 1 2 4 5 6" sims/run_interval_large.sh
set -euo pipefail
PY=${PY:-.venv-sims/bin/python}
P=${P:-4e-3}

if pgrep -f "venv-sims/bin/python" >/dev/null; then
  echo "a simulation (or leftover workers) is alive:"; pgrep -fl "venv-sims/bin/python"
  exit 1
fi
trap 'trap - TERM; kill 0' INT TERM
caffeinate -i -w $$ &

for g in ${GENS:-3 0 1 2 4 5 6}; do
  echo "=== gen$g large distances $(date)"
  $PY -m sims.experiments.interval --noise "gen$g" --p "$P" --d 7 9 11 --quiet
  $PY -m sims.experiments.interval --noise "gen$g" --p "$P" --d 13 --quiet
  $PY -m sims.experiments.interval --noise "gen$g" --p "$P" --d 15 --quiet
  $PY -m sims.experiments.interval --noise "gen$g" --p "$P" --d 7 9 11 13 15 --analyse-only --quiet
  echo "gen$g DONE $(date)"
done
echo ALL DONE
