#!/usr/bin/env bash
# Experiment 11 (decision 70) at every other generation: the full grid of sims/run_interval.sh, d = 3-9, for
# gen0, gen1, gen2, gen4, gen5, gen6 in turn (gen3 is the reference, run on its own). Counts already saved
# (the gen0 and gen6 checks) are reused. Each generation writes new configs/fits/interval_<gen>_<time>.yaml.
# Run from ion-estimator/.
set -euo pipefail
for g in ${GENS:-0 1 2 4 5 6}; do
  echo "=== gen$g $(date)"
  NOISE=gen$g sims/run_interval.sh
done
echo ALL DONE
