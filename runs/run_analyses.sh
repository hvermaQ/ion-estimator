#!/usr/bin/env bash
# Run the estimator over many circuits × hardware generations × model configs, in the background.
#
# By default the batch detaches with nohup, so it keeps running if the terminal closes, and returns
# immediately. Every run gets its own folder under runs/results/<name>_<timestamp>/ (decision 63):
#   inputs/        the circuit list, the circuits themselves (inputs/circuits/) and the configs used
#   frontier/<circuit>/<hardware>.json   every frontier point in full, with its qubit profile
#   points.csv.gz  one row per scheduled point of every job (collected from points/ at the end)
#   summary/       the summary tables (scripts/summarize_runs.py)
#   logs/          one log per job                 status.txt   exit code per job
#   driver.log     progress of the batch          driver.pid   PID of the batch (to stop it)
#   DONE           written when the batch finishes
#
# Usage (from anywhere):
#   runs/run_analyses.sh                         # every circuit × generations 0-6 × the roadmap model, detached
#   runs/run_analyses.sh -j 8 -n roadmap         # 8 parallel jobs instead of the default, run name "roadmap"
#   runs/run_analyses.sh -c runs/circuits_small.txt -H "gen3 gen4" -m "roadmap"
#   runs/run_analyses.sh -n fitted -F configs/fits   # linked to the simulations' fit files
#   runs/run_analyses.sh --foreground            # stay attached (e.g. inside another job system)
#
# Options:
#   -j N          parallel jobs (default: number of CPUs minus one)
#   -c FILE       circuit list, one per line: <spec> [key=value ...] (default runs/circuits.txt)
#   -H "a b"      hardware configs: names in configs/hardware/ (or old_configs/) or paths
#                 (default: generations 0-6)
#   -m "a b"      model configs: names in configs/model/ or paths (default: roadmap)
#   -n NAME       run name prefix (default: run)
#   -F DIR        link the run to the simulations (decision 68e): use the fitted A and p_th saved in DIR
#                 (e.g. configs/fits) instead of the values assumed in the hardware files. Without -F
#                 the run uses the assumed values, as before.
#   -D NAME       decoder whose fitted values are used with -F (default pymatching)
#   -I NAME       injection protocol whose fitted c_inj is used with -F: hook or corner (default hook)
#   --foreground  do not detach
#
# The chip (tiles, factory placement and count) is chosen per circuit by the solver (decisions 55, 57),
# so there are no layout variants to list.
#
# Monitor:  tail -f runs/results/<run>/driver.log
# Stop:     kill "$(cat runs/results/<run>/driver.pid)"     (stops the batch and its running jobs)
#
# Written for macOS /bin/bash 3.2 as well as newer bash: no `wait -n`, no associative arrays.

set -u

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
PY="$ROOT/.venv/bin/python"

# Default parallelism: every CPU but one (each job is a single-threaded Python process).
n_cpu=$(sysctl -n hw.ncpu 2>/dev/null || nproc 2>/dev/null || echo 4)
JOBS=$(( n_cpu > 1 ? n_cpu - 1 : 1 ))
CIRCUITS="$HERE/circuits.txt"
HARDWARE="gen0 gen1 gen2 gen3 gen4 gen5 gen6"
MODELS="roadmap"
NAME="run"
FOREGROUND=0
FITS=""
FIT_DECODER="pymatching"
FIT_INJECTION="hook"

ORIG_ARGS=("$@")
while [ $# -gt 0 ]; do
    case "$1" in
        -j) JOBS="$2"; shift 2 ;;
        -c) CIRCUITS="$2"; shift 2 ;;
        -H) HARDWARE="$2"; shift 2 ;;
        -m) MODELS="$2"; shift 2 ;;
        -n) NAME="$2"; shift 2 ;;
        -F) FITS="$2"; shift 2 ;;
        -D) FIT_DECODER="$2"; shift 2 ;;
        -I) FIT_INJECTION="$2"; shift 2 ;;
        --foreground) FOREGROUND=1; shift ;;
        -h|--help) sed -n '2,42p' "$0"; exit 0 ;;
        *) echo "unknown option: $1 (try --help)" >&2; exit 2 ;;
    esac
done

# The fits folder as an absolute path (a relative one is taken from the current folder, then from the package).
if [ -n "$FITS" ]; then
    if [ -d "$FITS" ]; then FITS=$(cd "$FITS" && pwd); elif [ -d "$ROOT/$FITS" ]; then FITS=$(cd "$ROOT/$FITS" && pwd); fi
    fitflags=(--fits "$FITS" --fit-decoder "$FIT_DECODER" --fit-injection "$FIT_INJECTION")
fi

resolve_cfg() {   # resolve_cfg <kind> <name-or-path>
    if [ -f "$2" ]; then echo "$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"
    elif [ -f "$ROOT/configs/$1/$2.yaml" ]; then echo "$ROOT/configs/$1/$2.yaml"
    elif [ -f "$ROOT/configs/$1/old_configs/$2.yaml" ]; then echo "$ROOT/configs/$1/old_configs/$2.yaml"
    else echo ""; fi
}

# ---------------------------------------------------------------------------------------------
# Parent: check inputs, create the run folder, then detach (or continue in the foreground).
# ---------------------------------------------------------------------------------------------
if [ -z "${RUNS_CHILD:-}" ]; then
    [ -x "$PY" ] || { echo "no virtual environment at $ROOT/.venv (see README.md: Install)" >&2; exit 1; }
    [ -f "$CIRCUITS" ] || { echo "circuit list not found: $CIRCUITS" >&2; exit 1; }
    for h in $HARDWARE; do [ -n "$(resolve_cfg hardware "$h")" ] || { echo "hardware config not found: $h" >&2; exit 1; }; done
    for m in $MODELS; do [ -n "$(resolve_cfg model "$m")" ] || { echo "model config not found: $m" >&2; exit 1; }; done
    if [ -n "$FITS" ]; then
        [ -d "$FITS" ] || { echo "fits folder not found: $FITS" >&2; exit 1; }
        for h in $HARDWARE; do
            f="$FITS/memory_$(basename "$(resolve_cfg hardware "$h")" .yaml).yaml"
            [ -f "$f" ] || { echo "no memory fit for $h: $f not found (run without -F to use assumed values)" >&2; exit 1; }
        done
    fi

    STAMP=$(date +%Y%m%d_%H%M%S)
    RUN_DIR="$HERE/results/${NAME}_${STAMP}"
    mkdir -p "$RUN_DIR/logs" "$RUN_DIR/frontier" "$RUN_DIR/points" "$RUN_DIR/inputs"
    cp "$CIRCUITS" "$RUN_DIR/inputs/circuits.txt"
    for h in $HARDWARE; do cp "$(resolve_cfg hardware "$h")" "$RUN_DIR/inputs/"; done
    for m in $MODELS; do cp "$(resolve_cfg model "$m")" "$RUN_DIR/inputs/model_$(basename "$(resolve_cfg model "$m")")"; done
    if [ -n "$FITS" ]; then
        mkdir -p "$RUN_DIR/inputs/fits"
        for h in $HARDWARE; do                 # every fit file of this hardware, and the 15-to-1 counts
            hn=$(basename "$(resolve_cfg hardware "$h")" .yaml)
            for f in "$FITS"/*_"$hn".yaml "$FITS/distill_15to1.yaml"; do [ -f "$f" ] && cp "$f" "$RUN_DIR/inputs/fits/"; done
        done
    fi
    {
        echo "started: $(date)"
        echo "jobs: $JOBS"; echo "circuits: $CIRCUITS"; echo "hardware: $HARDWARE"; echo "models: $MODELS"
        if [ -n "$FITS" ]; then echo "error values: fitted ($FIT_DECODER, injection $FIT_INJECTION), from $FITS"; else echo "error values: assumed (config files)"; fi
        echo "git: $(cd "$ROOT" && git rev-parse --short HEAD 2>/dev/null || echo unknown)"
    } > "$RUN_DIR/inputs/manifest.txt"

    export RUNS_CHILD=1 RUN_DIR
    if [ "$FOREGROUND" -eq 1 ]; then
        exec "$0" "${ORIG_ARGS[@]+"${ORIG_ARGS[@]}"}"
    fi
    nohup "$0" "${ORIG_ARGS[@]+"${ORIG_ARGS[@]}"}" > "$RUN_DIR/driver.log" 2>&1 < /dev/null &
    echo $! > "$RUN_DIR/driver.pid"
    echo "Started batch in the background (PID $(cat "$RUN_DIR/driver.pid"))."
    echo "  run folder: $RUN_DIR"
    echo "  monitor:    tail -f \"$RUN_DIR/driver.log\""
    echo "  stop:       kill \"\$(cat \"$RUN_DIR/driver.pid\")\""
    exit 0
fi

# ---------------------------------------------------------------------------------------------
# Child: run every job, at most $JOBS at a time.
# ---------------------------------------------------------------------------------------------
# The whole batch body is one brace group: bash reads it completely before running it, so editing
# this file while a batch is running cannot change or break the running batch.
{
cd "$ROOT" || exit 1
echo $$ > "$RUN_DIR/driver.pid"
# Save every circuit of this batch as files (JSON + OpenQASM 2) next to its other inputs.
"$PY" -W ignore "$ROOT/scripts/export_circuits.py" -c "$CIRCUITS" -o "$RUN_DIR/inputs/circuits" \
    > "$RUN_DIR/logs/_export_circuits.log" 2>&1 || echo "$(date '+%H:%M:%S') warning: circuit export failed (see logs/_export_circuits.log)"

stop_all() {
    echo "$(date '+%H:%M:%S') stopping: killing running jobs"
    kill $(jobs -p) 2>/dev/null
    echo "stopped: $(date)" >> "$RUN_DIR/inputs/manifest.txt"
    exit 1
}
trap stop_all TERM INT

sanitize() { echo "$1" | sed -e 's#^builtin:##' -e 's#[^A-Za-z0-9_.=-]#_#g'; }

n_models=$(echo $MODELS | wc -w | tr -d ' ')

n_total=0
n_launched=0
# count jobs first, for progress messages
while IFS= read -r line || [ -n "$line" ]; do
    case "$line" in ''|\#*) continue ;; esac
    for h in $HARDWARE; do
        hw_tag="$(basename "$(resolve_cfg hardware "$h")" .yaml)"
        for m in $MODELS; do
            model_tag="$(basename "$(resolve_cfg model "$m")" .yaml)"
            n_total=$((n_total + 1))
        done
    done
done < "$CIRCUITS"
echo "$(date '+%H:%M:%S') batch of $n_total jobs, $JOBS at a time"

while IFS= read -r line || [ -n "$line" ]; do
    case "$line" in ''|\#*) continue ;; esac
    set -- $line
    spec="$1"; shift
    argflags=()
    tag="$(sanitize "$spec")"
    for kv in "$@"; do argflags+=(--arg "$kv"); tag="${tag}_$(sanitize "$kv")"; done
    for h in $HARDWARE; do
        hw_file="$(resolve_cfg hardware "$h")"; hw_tag="$(basename "$hw_file" .yaml)"
        for m in $MODELS; do
            model_file="$(resolve_cfg model "$m")"; model_tag="$(basename "$model_file" .yaml)"
            job="${tag}__${hw_tag}__${model_tag}"
            # one model in the batch: frontier/<circuit>/<hardware>.json; several: the model is in the name
            fname="$hw_tag"; [ "$n_models" -gt 1 ] && fname="${hw_tag}__${model_tag}"
            while [ "$(jobs -rp | wc -l | tr -d ' ')" -ge "$JOBS" ]; do sleep 1; done
            n_launched=$((n_launched + 1))
            echo "$(date '+%H:%M:%S') [$n_launched/$n_total] start $job"
            (
                "$PY" -W ignore "$ROOT/scripts/run_estimate.py" \
                    --circuit "$spec" "${argflags[@]+"${argflags[@]}"}" \
                    --hardware "$hw_file" --model "$model_file" "${fitflags[@]+"${fitflags[@]}"}" \
                    --batch-dir "$RUN_DIR" --job "$job" --frontier-name "$fname" --quiet \
                    > "$RUN_DIR/logs/$job.log" 2>&1 < /dev/null
                code=$?
                echo "$code $job" >> "$RUN_DIR/status.txt"
                echo "$(date '+%H:%M:%S') done  $job (exit $code)"
            ) &
        done
    done
done < "$CIRCUITS"

wait
n_fail=$(awk '$1 != 0' "$RUN_DIR/status.txt" 2>/dev/null | wc -l | tr -d ' ')
echo "$(date '+%H:%M:%S') all $n_total jobs finished, $n_fail failed"
"$PY" -W ignore "$ROOT/scripts/summarize_runs.py" "$RUN_DIR" || echo "summary failed"
echo "finished: $(date)" >> "$RUN_DIR/inputs/manifest.txt"
date > "$RUN_DIR/DONE"
exit 0
}
