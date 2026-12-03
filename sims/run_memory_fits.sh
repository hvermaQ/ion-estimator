#!/usr/bin/env bash
# Memory fits in the background: the set-up check (uniform noise), then one fit per hardware generation
# (docs/simulation_plan.md, experiments 1; design decision 68). Detached with nohup and kept awake with
# caffeinate, so it survives a closed terminal; counts are saved as they come and a rerun resumes.
#
#   sims/run_memory_fits.sh                      # uniform, then gen0 ... gen6; matching first, then bposd
#   sims/run_memory_fits.sh --after <file>       # start only once <file> exists (e.g. a batch's DONE)
#   sims/run_memory_fits.sh --noises "uniform gen0"
#
# Monitor:  tail -f sims/results/logs/memory_fits.log      Stop:  kill "$(cat sims/results/logs/memory_fits.pid)"
# Fits are written to configs/fits/memory_<noise>.yaml.

set -u
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
PY="$ROOT/.venv-sims/bin/python"
LOGS="$HERE/results/logs"
NOISES="uniform gen0 gen1 gen2 gen3 gen4 gen5 gen6"
AFTER=""
FOREGROUND=0
while [ $# -gt 0 ]; do
  case "$1" in
    --after) AFTER="$2"; shift 2 ;;
    --noises) NOISES="$2"; shift 2 ;;
    --foreground) FOREGROUND=1; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
mkdir -p "$LOGS"

if [ "$FOREGROUND" -eq 0 ]; then
  nohup caffeinate -i "$0" --foreground --noises "$NOISES" ${AFTER:+--after "$AFTER"} >> "$LOGS/memory_fits.log" 2>&1 &
  echo $! > "$LOGS/memory_fits.pid"
  echo "Started in the background (PID $!).  monitor: tail -f \"$LOGS/memory_fits.log\""
  exit 0
fi

stamp() { date "+%Y-%m-%d %H:%M:%S"; }
cd "$ROOT" || exit 1
rm -f "$LOGS/memory_fits.DONE"
if [ -n "$AFTER" ]; then
  echo "$(stamp) waiting for $AFTER"
  until [ -f "$AFTER" ]; do sleep 15; done
fi
# Matching first for every noise (fast), then the hypergraph decoder (slow; d <= 5, fewer shots).
for dec in pymatching bposd; do
  for nz in $NOISES; do
    echo "$(stamp) start memory fit: $nz [$dec]"
    if [ "$dec" = pymatching ]; then
      "$PY" -m sims.experiments.memory --noise "$nz" --decoders pymatching --quiet
    else
      "$PY" -m sims.experiments.memory --noise "$nz" --decoders pymatching bposd --bposd-max-shots 300000 --quiet
    fi
    echo "$(stamp) done  memory fit: $nz [$dec] (exit $?)"
  done
done
echo "$(stamp) all memory fits finished"
date > "$LOGS/memory_fits.DONE"
