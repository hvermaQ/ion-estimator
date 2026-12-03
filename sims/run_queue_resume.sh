#!/usr/bin/env bash
# Resume of the 2026-11-24 run plan after the first queue was stopped (the session that started it ended,
# 2026-11-24 ~17:30, during stage 2.2). Detached: start it with nohup so it outlives the session.
#   2.2  CNOT gen3, ordered + BP-OSD; counts resume from sims/results; --bp-max-shots pins the d = 5 cap at the
#        value of the first run (15,634), since collect_bp re-times and would otherwise reset it
#   1.3  experiment 11 at large distances, gen3
#   gate sims/interval_gate.py gen3: 1.4 runs only if it passes (RUN_14)
#   then sims/run_queue_s3.sh (3.1, 3.2, scale check, 1.4, 3.3, 2.3)
# Run from ion-estimator/.
set -uo pipefail
PY=${PY:-.venv-sims/bin/python}
stamp() { date "+%Y-%m-%d %H:%M:%S"; }
if pgrep -f "venv-sims/bin/python" >/dev/null; then
  echo "a simulation (or leftover workers) is alive:"; pgrep -fl "venv-sims/bin/python"; exit 1
fi
caffeinate -ims -w $$ &
echo "$(stamp) start 2.2 cnot gen3 (resume)"
$PY -m sims.experiments.cnot --noise gen3 --decoders ordered bposd --bp-max-shots 15634 --quiet
echo "$(stamp) done  2.2 cnot gen3 (exit $?)"
echo "$(stamp) start 1.3 interval large gen3"
GENS=3 sims/run_interval_large.sh
echo "$(stamp) done  1.3 (exit $?)"
$PY -m sims.interval_gate gen3
gate=$?
echo "$(stamp) gate exit $gate"
RUN_14=$([ "$gate" -eq 0 ] && echo 1 || echo 0) sims/run_queue_s3.sh
echo "$(stamp) RESUME QUEUE DONE"
