#!/usr/bin/env bash
# Run plan of 2026-11-24, series S1 (interval trade-off) and S2 (v1.9 decoders), gen3 stages, in order:
#   1.2  refresh check (decision 71d): wait τ* → CNOT, with and without a fresh round first, d = 3, 5, 7
#   2.1  Y state with correlated matching and BP-OSD beside plain matching (decision 74)
#   2.2  CNOT with ordered matching and BP-OSD (α_th; one round per CNOT against two)
#   1.3  experiment 11 at large distances for gen3 (d = 7-15 at p 4e-3; gate before the other generations)
# Stops after 1.3: the d = 7, 9 overlap with the 2e-3 run is checked before 1.4 (GENS="0 1 2 4 5 6"
# sims/run_interval_large.sh) is started. Every stage writes new timestamped fit files; saved counts are
# resumed by sinter, nothing is written over. A failed stage is logged and the next one still runs.
#
# Run from ion-estimator/:   sims/run_queue_s1s2.sh
set -uo pipefail
PY=${PY:-.venv-sims/bin/python}
stamp() { date "+%Y-%m-%d %H:%M:%S"; }

if pgrep -f "venv-sims/bin/python" >/dev/null; then
  echo "a simulation (or leftover workers) is alive:"; pgrep -fl "venv-sims/bin/python"
  exit 1
fi
caffeinate -ims -w $$ &

run() {  # name, command...
  local name=$1; shift
  echo "$(stamp) start $name: $*"
  "$@"
  local code=$?
  echo "$(stamp) done  $name (exit $code)"
}

run "1.2 refresh gen3"       $PY -m sims.experiments.refresh --noise gen3 --d 3 5 7 --quiet
run "2.1 ystate gen3"        $PY -m sims.experiments.ystate --noise gen3 --decoders correlated pymatching bposd --quiet
run "2.2 cnot gen3"          $PY -m sims.experiments.cnot --noise gen3 --decoders ordered bposd --quiet
run "1.3 interval large gen3" env GENS=3 sims/run_interval_large.sh
echo "$(stamp) QUEUE DONE"
