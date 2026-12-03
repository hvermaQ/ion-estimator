#!/usr/bin/env bash
# Generate the fit data at scale, in the background: every experiment x noise x decoder, resumable.
#
#   sims/run_fits.sh --plan                          # list the stages and what they would run; start nothing
#   sims/run_fits.sh                                 # every experiment; uniform + gen0-6
#   sims/run_fits.sh --experiments "memory cnot" --noises "gen0 gen3 gen6" --decoders "matching"
#   sims/run_fits.sh --after <file>                  # start only once <file> exists (e.g. another run's DONE)
#
# Options:
#   --experiments "a b"   memory, idle, cnot, timing, tgadget, chain, injection, ystate, cultivation, distill
#                         (default: all). injection (its published protocols), ystate and cultivation need
#                         the published circuits in sims/external (sims/published.py); distill needs no noise
#                         and runs once.
#   --noises "a b"        uniform, gen0 ... gen6 (default: all; idle and timing skip uniform)
#   --decoders "a b"      matching (pymatching for one patch, ordered for CNOTs), bposd, bplsd, belieffind
#                         (default: all four)
#   --bp-budget S         seconds of decoding per task for the belief-propagation decoders (default 300);
#                         it caps their shots, so it sets both their run time and their error bars
#   --name NAME           log name (default fits): sims/results/logs/NAME.log, NAME.pid, NAME.DONE
#   --foreground          do not detach
#
# Order: matching for every experiment and noise first (minutes each), then the belief-propagation
# decoders one after another (slow). Counts are kept in sims/results/ and a rerun resumes from them;
# fits are written to configs/fits/. The run is detached (nohup) and keeps the machine awake (caffeinate):
# it goes on with the screen off and no one at the keyboard. On battery, closing the lid still sleeps the
# machine; the run then continues where it stopped when the machine wakes.
#
# Monitor:  tail -f sims/results/logs/fits.log      Stop:  kill "$(cat sims/results/logs/fits.pid)"
# Summary:  .venv-sims/bin/python -m sims.summarize_fits

set -u
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
PY="$ROOT/.venv-sims/bin/python"
LOGS="$HERE/results/logs"
EXPERIMENTS="memory idle cnot timing tgadget chain injection ystate cultivation distill"
NOISES="uniform gen0 gen1 gen2 gen3 gen4 gen5 gen6"
DECODERS="matching bposd bplsd belieffind"
BUDGET=300
NAME="fits"
AFTER=""
FOREGROUND=0
PLAN=0
ORIG_ARGS=("$@")
while [ $# -gt 0 ]; do
  case "$1" in
    --experiments) EXPERIMENTS="$2"; shift 2 ;;
    --noises) NOISES="$2"; shift 2 ;;
    --decoders) DECODERS="$2"; shift 2 ;;
    --bp-budget) BUDGET="$2"; shift 2 ;;
    --name) NAME="$2"; shift 2 ;;
    --after) AFTER="$2"; shift 2 ;;
    --foreground) FOREGROUND=1; shift ;;
    --plan) PLAN=1; shift ;;
    -h|--help) sed -n '2,28p' "$0"; exit 0 ;;
    *) echo "unknown option: $1 (try --help)" >&2; exit 2 ;;
  esac
done
[ -x "$PY" ] || { echo "no simulation environment at $ROOT/.venv-sims" >&2; exit 1; }

# One line per stage: "<experiment> <noise> <decoder as the script calls it>"
stages() {
  for dec in $DECODERS; do
    for ex in $EXPERIMENTS; do
      if [ "$ex" = distill ]; then
        [ "$dec" = matching ] && echo "distill - -"            # fault counting: no noise, no decoder
        continue
      fi
      for nz in $NOISES; do
        case "$ex" in idle|timing|cultivation) [ "$nz" = uniform ] && continue ;; esac
        if [ "$ex" = timing ]; then
          [ "$dec" = matching ] && echo "timing $nz all"       # one timing pass covers every decoder
          continue
        fi
        name="$dec"
        if [ "$dec" = matching ]; then
          case "$ex" in
            cnot|tgadget|chain) name=ordered ;;
            cultivation) name=none ;;                          # fully post-selected: nothing to decode
            *) name=pymatching ;;
          esac
        else
          # the belief-propagation decoders are wired into these experiments only
          case "$ex" in memory|idle|cnot) ;; *) continue ;; esac
        fi
        echo "$ex $nz $name"
      done
    done
  done
}

if [ "$PLAN" -eq 1 ]; then
  n=$(stages | wc -l | tr -d ' ')
  echo "$n stages, in this order (belief-propagation decoders: $BUDGET s of decoding per task):"
  stages | awk '{printf "  %-7s %-8s %s\n", $1, $2, $3}'
  echo "A belief-propagation stage takes at most: its tasks x $BUDGET s / $(( $(sysctl -n hw.ncpu 2>/dev/null || echo 4) - 1 )) workers"
  echo "(memory 28 tasks at d <= 5, cnot 84). Matching stages are not capped by time."
  exit 0
fi

mkdir -p "$LOGS"
if [ "$FOREGROUND" -eq 0 ]; then
  # -i: no idle sleep; -m: disks stay up; -s: no system sleep while on mains power. The display may sleep.
  nohup caffeinate -ims "$0" "${ORIG_ARGS[@]+"${ORIG_ARGS[@]}"}" --foreground >> "$LOGS/$NAME.log" 2>&1 < /dev/null &
  echo $! > "$LOGS/$NAME.pid"
  echo "Started in the background (PID $!)."
  echo "  monitor: tail -f \"$LOGS/$NAME.log\""
  echo "  stop:    kill \"\$(cat \"$LOGS/$NAME.pid\")\""
  exit 0
fi

stamp() { date "+%Y-%m-%d %H:%M:%S"; }
# decoders timed: those being run (matching = pymatching and ordered)
TIMED=""
for dec in $DECODERS; do
  if [ "$dec" = matching ]; then TIMED="$TIMED pymatching ordered"; else TIMED="$TIMED $dec"; fi
done
cd "$ROOT" || exit 1
rm -f "$LOGS/$NAME.DONE"
if [ -n "$AFTER" ]; then
  echo "$(stamp) waiting for $AFTER"
  until [ -f "$AFTER" ]; do sleep 15; done
fi
failed=0
while read -r ex nz dec; do
  echo "$(stamp) start $ex $nz [$dec]"
  case "$ex" in
    timing) "$PY" -m sims.experiments.timing --noise "$nz" --decoders $TIMED ;;
    distill) "$PY" -m sims.experiments.distill ;;
    *)      "$PY" -m "sims.experiments.$ex" --noise "$nz" --decoders "$dec" --bp-budget "$BUDGET" --quiet ;;
  esac
  code=$?
  [ "$code" -ne 0 ] && failed=$((failed + 1))
  echo "$(stamp) done  $ex $nz [$dec] (exit $code)"
done < <(stages)
"$PY" -m sims.summarize_fits || true
echo "$(stamp) all stages finished ($failed failed)"
date > "$LOGS/$NAME.DONE"
