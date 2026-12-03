#!/usr/bin/env bash
# Run a batch twice, one after the other, and compare: first on the values assumed in the config files,
# then linked to the simulations' fits (decision 68e). Detached; every other option goes to
# runs/run_analyses.sh unchanged (-c, -H, -m, -j).
#
#   runs/run_both.sh -n roadmap                          # every circuit x generations 0-6, both ways
#   runs/run_both.sh -n small -c runs/circuits_small.txt -F configs/fits -D pymatching
#
#   -n NAME   run name prefix: the batches are NAME_assumed_<time> and NAME_fitted_<time> (default: run)
#   -F DIR    fits folder (default configs/fits)        -D NAME   decoder of the fitted run (default pymatching)
#   -I NAME   injection protocol of the fitted run: hook or corner (default hook)
#
# Log: runs/results/NAME_both.log. The comparison is written to the assumed run's summary/ folder
# (scripts/compare_runs.py). The second batch starts only when the first has finished.

set -u
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
NAME="run"; FITS="$ROOT/configs/fits"; DEC="pymatching"; INJ="hook"; FOREGROUND=0; PASS=()
ORIG_ARGS=("$@")
while [ $# -gt 0 ]; do
  case "$1" in
    -n) NAME="$2"; shift 2 ;;
    -F) FITS="$2"; shift 2 ;;
    -D) DEC="$2"; shift 2 ;;
    -I) INJ="$2"; shift 2 ;;
    --foreground) FOREGROUND=1; shift ;;
    -h|--help) sed -n '2,14p' "$0"; exit 0 ;;
    -j|-c|-H|-m) PASS+=("$1" "$2"); shift 2 ;;
    *) echo "unknown option: $1 (try --help)" >&2; exit 2 ;;
  esac
done
mkdir -p "$HERE/results"
LOG="$HERE/results/${NAME}_both.log"
if [ "$FOREGROUND" -eq 0 ]; then
  nohup caffeinate -i "$0" "${ORIG_ARGS[@]+"${ORIG_ARGS[@]}"}" --foreground >> "$LOG" 2>&1 < /dev/null &
  echo "Started both batches in the background (PID $!).  monitor: tail -f \"$LOG\""
  exit 0
fi
newest() { ls -d "$HERE/results/$1"_2* 2>/dev/null | tail -1; }
echo "$(date) assumed values"
"$HERE/run_analyses.sh" --foreground -n "${NAME}_assumed" "${PASS[@]+"${PASS[@]}"}" || exit 1
A=$(newest "${NAME}_assumed")
echo "$(date) fitted values ($DEC, injection $INJ, $FITS)"
"$HERE/run_analyses.sh" --foreground -n "${NAME}_fitted" -F "$FITS" -D "$DEC" -I "$INJ" "${PASS[@]+"${PASS[@]}"}" || exit 1
B=$(newest "${NAME}_fitted")
"$ROOT/.venv/bin/python" "$ROOT/scripts/compare_runs.py" "$A" "$B"
echo "$(date) finished: $A  $B"
