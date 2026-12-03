# Batch runs

`run_analyses.sh` runs the estimator over every combination of circuits × hardware files × model
files, several jobs at a time. By default it detaches with `nohup`, so a batch survives closing the
terminal.

```bash
runs/run_analyses.sh                                   # every circuit in runs/circuits.txt,
                                                       # generations 0-6, the roadmap model
runs/run_analyses.sh -j 8 -n roadmap                   # 8 jobs at a time (default: CPUs − 1), named roadmap
runs/run_analyses.sh -H "gen3 gen4" -m "roadmap" -c my_circuits.txt
runs/run_analyses.sh --help
```

Run it from a clone. It always uses `.venv/bin/python`, so the environment must be the one the main
[README](../README.md) creates, at `.venv` in the repository root (activating it is not needed).

## Circuit lists

`circuits.txt` lists one circuit per line: a spec (`builtin:<name>`, or a `.json`, `.qasm` or `.ll`
file) followed by builder arguments as `key=value`. `circuits_small.txt` is a short list for trying
things out. `ion-circuits` (or `scripts/list_circuits.py`) lists the built-ins.

## What a batch writes

Each batch gets a folder `runs/results/<name>_<timestamp>/`:

| File | Contents |
|---|---|
| `frontier/<circuit>/<hardware>.json` | every frontier point of one circuit on one hardware file, in full: qubits (peak, average, split), chip size, runtime, error terms, blueprint, bottleneck shares, qubit profile; and the job's point counts (scheduled, skipped, rejected by reason) |
| `points.csv.gz` | one row per scheduled point of every job: scan values, peak and average qubits, chip size, runtime, floors, error terms, accepted, reason |
| `summary/generations.md`, `.csv` | circuit × generation: the first generation each circuit runs in, the smallest and fastest frontier points per generation |
| `summary/frontier_points.csv` | one row per frontier point of every job |
| `summary/jobs.csv` | one row per job: point counts and rejection reasons |
| `inputs/` | the circuit list, the circuits, the configs and the git commit used (provenance) |
| `logs/`, `status.txt` | one log per job (the estimator's text summary); exit code per job |
| `driver.log`, `driver.pid` | progress; `kill "$(cat driver.pid)"` stops the batch and its running jobs |
| `DONE` | written when the batch has finished |

Monitor with `tail -f runs/results/<run>/driver.log`. Re-collect the summary at any time with
`.venv/bin/python scripts/summarize_runs.py runs/results/<run>`.

With more than one model file, the frontier files are named `<hardware>__<model>.json`. The chip of
any frontier point can be drawn with
`scripts/draw_chip.py --result runs/results/<run>/frontier/<circuit>/gen3.json`.

## Assumed against fitted values

`run_both.sh` runs one batch twice, one run after the other: first on the values assumed in the config
files, then with the values fitted by the simulations (`--fits`). `scripts/compare_runs.py` then
compares the two.

```bash
runs/run_both.sh -n roadmap                            # every circuit × generations 0-6, both ways
runs/run_both.sh -n small -c runs/circuits_small.txt
```

`run_both.sh` keeps the machine awake with macOS's `caffeinate`. On other systems, run the two batches
with `run_analyses.sh` instead, the second with `-F configs/fits`.

`runs/results/` is ignored by git.
