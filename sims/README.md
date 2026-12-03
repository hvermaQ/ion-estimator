# Simulations

Stim simulations of the estimator's own circuits under a trapped-ion noise model. Their fits replace
the estimator's assumed error and decoder parameters when it runs with `--fits`. The experiments, the
choices behind them and their status are in
[docs/simulation_plan.md](../docs/simulation_plan.md).

| Folder or file | Contents |
|---|---|
| `experiments/` | one script per experiment; each samples, fits and writes its fit to `configs/fits/` (see [Running](#running)) |
| `results/` | raw counts (Stim/sinter CSV), one file per experiment, noise model and decoder; a rerun resumes from them |
| `*.py` | circuits (memory, CNOT, gadgets, injection, distillation), noise model, decoders, fitting, sampling |
| `run_*.sh` | background runners for whole series of experiments |
| `tests/` | tests in the same levels as the estimator's ([docs/testing.md](../docs/testing.md)) |

## Environment

The simulations need Stim, sinter, PyMatching, `ldpc` (BP-OSD), NumPy and SciPy on top of the
estimator. To reproduce the stored results with the exact versions they used (Python 3.13), run from
the repository root:

```bash
python3 -m venv .venv-sims
.venv-sims/bin/pip install -r sims/requirements-sims.txt
.venv-sims/bin/pip install --no-deps -e .
```

To use current versions instead, run `.venv-sims/bin/pip install -e ".[sims]"`. The run scripts use
`.venv-sims/bin/python` by default; set `PY=...` to use another interpreter.

The Selene cross-check (`selene_check.py`, `tests/external/test_selene.py`) needs its own environment,
built the same way from `sims/requirements-selene.txt` into `.venv-selene`.

Three experiments (injection with its published protocols, the in-place Y state, and cultivation) start
from published Stim circuits. Download them once from Zenodo into `sims/external/` (about 140 MB,
ignored by git):

```bash
.venv-sims/bin/python -c "from sims import published; [published.fetch(n) for n in published.RECORDS]"
```

## Running

Run every command from the repository root:

```bash
.venv-sims/bin/python -m sims.experiments.memory --noise gen3 --decoders pymatching bposd
.venv-sims/bin/python -m sims.experiments.cnot --noise gen3 --decoders ordered bposd
.venv-sims/bin/python -m sims.summarize_fits          # configs/fits/summary.md
```

| Experiment | Fits |
|---|---|
| `memory` | `A` and `p_th` of `p_L = A·(p/p_th)^((d+1)/2)` on the estimator's own round |
| `idle` | whether waiting enters the logical error as the estimator assumes |
| `cnot` | the threshold penalty `α_th` of transversal CNOTs, and whether one round per CNOT suffices |
| `chain` | how many patches a chain of CNOTs needs decoded together |
| `tgadget` | the decode window `k` of the T gadget |
| `injection` | the error of an injected state, the share of attempts discarded, the checked rounds |
| `distill` | `c_out` and `c_rej` of 15-to-1 distillation (fault counting, no noise model) |
| `cultivation` | the first stage of cultivation, from the published circuits with this noise model |
| `ystate` | in-place Y-state preparation and readout, from the published circuits |
| `timing` | decode time against decoding-graph size |
| `interval` | how often a waiting patch needs a round (the tuned syndrome-extraction interval) |
| `erasure` | the overhead factor of heralded erasures (ion loss) on memory |
| `refresh` | whether a gate after skipped rounds needs a fresh round first |

Each experiment writes its fit to `configs/fits/`, the folder the estimator reads with `--fits`:
`cnot`, `ystate`, `erasure`, `interval` and `refresh` add a new timestamped file
(`<experiment>_<noise>_<date>_<time>.yaml`; the estimator reads the newest), the others update
`<experiment>_<noise>.yaml` in place. Those files ship with the package, so a rerun changes the fits
your estimates use. Counts already in `results/` are reused, so rerunning with the same options gives
the same fit (only the date and commit in the file change). `git diff configs/fits` shows what changed;
`--fits-dir`, where an experiment has it, writes elsewhere.

Each module's `--help` lists its options. `--noise` takes `uniform` or a hardware generation (`gen0`
to `gen6`), whose error rates and times set the noise.

`run_fits.sh` generates every fit at scale (experiments × noise models × decoders) in the background
and can be resumed. `run_fits.sh --plan` lists what it would run. The background runners keep the
machine awake with macOS's `caffeinate`; on other systems, run the experiment modules directly as
above.

## Tests

```bash
.venv-sims/bin/python -m pytest sims/tests                          # unit, component, invariant: about a minute
.venv-sims/bin/python -m pytest sims/tests -m "e2e or external"     # sampling, published circuits, Selene
```
