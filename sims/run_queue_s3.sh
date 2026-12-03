#!/usr/bin/env bash
# Run plan of 2026-11-24, second queue, started after the 1.3 gate of sims/run_queue_s1s2.sh:
#   3.1  erasure-only patterns at gen3, d = 3, 5, 7 (all up to 2 erased locations, 200,000 sampled per size
#        to d − 1); if any is decoded wrong, the rest of S3 is skipped
#   3.2  F table at gen3: heralded and pymatching (heralds ignored) at d = 3-9, BP-OSD at d <= 5, p_sim 2e-3;
#        then the scale check, heralded at p_sim 1e-3, d = 3, 5
#   1.4  experiment 11 at large distances, the other generations (RUN_14=0 skips it, if the 1.3 gate failed)
#   3.3  F table, heralded, the other generations
#   2.3  Y state (correlated, BP-OSD) and CNOT (ordered, BP-OSD), the other generations
# Every stage writes new timestamped files; nothing is written over. A failed stage is logged and the next
# one still runs (except S3 after a failed 3.1).
#
# Run from ion-estimator/:   sims/run_queue_s3.sh        (RUN_14=0 sims/run_queue_s3.sh)
set -uo pipefail
PY=${PY:-.venv-sims/bin/python}
OTHERS=${OTHERS:-"0 1 2 4 5 6"}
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
  return $code
}

S3=1
run "3.1 erasure check gen3" $PY -m sims.experiments.erasure --noise gen3 --check --d 3 5 7 || S3=0
if [ "$S3" -eq 1 ]; then
  run "3.2 erasure gen3" $PY -m sims.experiments.erasure --noise gen3 --decoders heralded pymatching bposd --quiet
  run "3.2 scale check gen3 p 1e-3" $PY -m sims.experiments.erasure --noise gen3 --p 1e-3 --d 3 5 --decoders heralded --quiet
else
  echo "$(stamp) 3.1 FAILED: S3 skipped"
fi
if [ "${RUN_14:-1}" -eq 1 ]; then
  run "1.4 interval large others" env GENS="$OTHERS" sims/run_interval_large.sh
fi
if [ "$S3" -eq 1 ]; then
  for g in $OTHERS; do
    run "3.3 erasure gen$g" $PY -m sims.experiments.erasure --noise "gen$g" --decoders heralded --quiet
  done
fi
for g in $OTHERS; do
  run "2.3 ystate gen$g" $PY -m sims.experiments.ystate --noise "gen$g" --decoders correlated bposd --quiet
  run "2.3 cnot gen$g"   $PY -m sims.experiments.cnot --noise "gen$g" --decoders ordered bposd --quiet
done
echo "$(stamp) QUEUE DONE"
