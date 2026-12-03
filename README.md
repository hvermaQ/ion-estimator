# ion-estimator

[![PyPI](https://img.shields.io/pypi/v/ion-estimator)](https://pypi.org/project/ion-estimator/)

A resource estimator for fault-tolerant quantum circuits on trapped-ion (QCCD) hardware.

Give it a logical circuit and a hardware description, and it tells you how many physical qubits
(ions) and how much time the circuit needs, and what limits it.

How it works, in brief:
- Each logical qubit is a **patch**: a block of ions encoding one qubit in the surface code.
- Patches wait in storage (the **shelf**) and are carried into a **gate zone**, where they are gated,
  checked and carried back. The estimator **schedules** every such trip on a model of the chip.
- T gates consume magic states made by **factories** elsewhere on the chip.
- It scans chip choices (code distance, number of factories, layout) and reports the **Pareto
  frontier**: the points where no other choice needs both fewer qubits and less time. Each point says
  what limits it (transport, factories, decoder, idling) and where its error budget goes.

Runtime, error and bottlenecks come out of the schedule itself rather than from closed-form formulas,
so effects such as a crowded gate zone, patches picking up errors while they wait and the decoder's
reaction time show up directly. [docs/glossary.md](https://github.com/hvermaQ/ion-estimator/blob/main/docs/glossary.md)
defines every term.

## Install

Python 3.12 or newer (developed on 3.13; the automatic tests run on 3.12 and 3.13).

**From PyPI**, to run estimates:

```bash
pip install ion-estimator              # built-in circuits, JSON gate lists and QIR files
pip install "ion-estimator[qiskit]"    # adds OpenQASM input and the Qiskit-library circuits
```

**From a clone**, for the tests, the simulations, batch runs and the plotting scripts:

```bash
git clone https://github.com/hvermaQ/ion-estimator
cd ion-estimator
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[qiskit,plots]"
```

The `plots` extra adds `matplotlib` for chip diagrams and plots. The hardware, model and fit files
ship inside the package, so the estimator finds them however it is installed; in a clone,
`configs/` at the repository root is a link to them (`src/ion_estimator/configs/`).

Either way, the install adds three commands: `ion-estimate`, `ion-lowering` and `ion-circuits`. The
examples below assume the environment they were installed in is active.

## Quick start

```bash
# the built-in circuits and the accepted input formats
ion-circuits

# what a circuit becomes before scheduling: logical operations, T count, rotations (no hardware needed)
ion-lowering --circuit builtin:toffoli --ops

# a full estimate: a Toffoli on hardware generation 3, with the chip chosen by the solver
ion-estimate --circuit builtin:toffoli --hardware gen3 --model roadmap
```

The estimate takes a few seconds. It prints a summary of the Pareto frontier and writes every
scanned point to `outputs/<circuit>__<hardware>__<model>.json` in the current folder, replacing an
earlier file of that name; `--out FILE` chooses another. Add `--trace` to keep the full schedule of
each frontier point. `--help` lists every option.

`--hardware` and `--model` take the name of a shipped file (see [Inputs](#inputs)) or a path to your own
file. **Always pass `--hardware`:** without it the estimator uses `example_placeholder`, made-up values
for the tests, not a real machine. Without `--model` it uses `default`.

Estimates that use cultivation (most models) usually print a warning like
`UserWarning: cultivation figures are published at p = 1e-3; p_2q = ... figures used unscaled`. It is
expected: the published cultivation figures are used as they are, so factory error is on the cautious
side. It does not mean the run failed.

If the summary says **No accepted point**, no chip choice met the error budget or fitted the
hardware; it lists the reasons. Try a later generation (`gen4`, `gen5`, ...) or the `roadmap` model,
which scans the most layouts.

In a clone, `scripts/run_estimate.py`, `scripts/show_lowering.py` and `scripts/list_circuits.py` are the
same tools; `run_estimate.py` writes to `outputs/` at the repository root wherever it is run from.

More examples:

```bash
# a 4-qubit QFT with 15-to-1 distillation as the magic-state factory (needs generation 4 or later)
ion-estimate --circuit builtin:qft --arg n=4 --hardware gen4 --model distillation

# let the solver pick among every factory design (cultivation, 15-to-1, shrink-and-measure, hybrids)
ion-estimate --circuit builtin:toffoli --hardware gen3 --model catalogue

# your own circuit (.qasm needs the qiskit extra), with the error and decoder values fitted by the
# simulations in sims/ (about half a minute)
ion-estimate --circuit my_circuit.qasm --hardware gen3 --model roadmap --fits

# your own hardware description: copy a shipped file, edit it, pass its path
# (change its `name:` line too: the output file is named after it, not after the file)
cp "$(python -c 'from ion_estimator.config import hardware_path; print(hardware_path("gen3"))')" my_machine.yaml
ion-estimate --circuit builtin:toffoli --hardware my_machine.yaml
```

To try the file formats, download the small example circuit
[circuits/bell_t.qasm](https://github.com/hvermaQ/ion-estimator/blob/main/circuits/bell_t.qasm)
(also as [.json](https://github.com/hvermaQ/ion-estimator/blob/main/circuits/bell_t.json) and
[.ll](https://github.com/hvermaQ/ion-estimator/blob/main/circuits/bell_t.ll)).

From Python:

```python
from ion_estimator.circuit import load_circuit
from ion_estimator.config import hardware_path, load_hardware, load_model, model_path
from ion_estimator.fits import link
from ion_estimator.report import summary_text, to_json
from ion_estimator.solver import estimate

circuit = load_circuit("builtin:toffoli")                  # or a .json / .qasm / .ll path
hardware = load_hardware(hardware_path("gen3"))            # a shipped file by name, or any path
model = load_model(model_path("default"))
# hardware, model = link(hardware, model)                 # optional: the shipped fits, as --fits
result = estimate(circuit, hardware, model)
print(summary_text(result))
to_json(result, "outputs/toffoli_gen3.json")
```

A Qiskit `QuantumCircuit` converts with `ion_estimator.qiskit_adapter.from_qiskit(qc)`.

## Inputs

An estimate takes three inputs: a circuit, a hardware file and a model file.

**Circuits.**
- `builtin:<name>`: 24 built-in circuits (Toffoli, adders, QFT, QPE, Grover, Ising Trotter steps,
  Qiskit-library arithmetic, and probes that stress one resource). Arguments go with `--arg key=value`.
  `ion-circuits` lists them.
- `.json`: a gate list in this package's format (example:
  [circuits/bell_t.json](https://github.com/hvermaQ/ion-estimator/blob/main/circuits/bell_t.json)).
- `.qasm`: OpenQASM 2 or 3, read through Qiskit (needs the `qiskit` extra).
- `.ll`: base-profile QIR as text.

The built-ins whose names start with `qk_` also need the `qiskit` extra.
[circuits/library/](https://github.com/hvermaQ/ion-estimator/tree/main/circuits/library) holds every
built-in as JSON and OpenQASM 2.

**Hardware** (`configs/hardware/`; pass the name, e.g. `--hardware gen3`).
- `gen0` to `gen6` are generations of a rule-based trapped-ion roadmap. Generation 0 uses measured
  values from current machines. Each later generation doubles the gate-zone capacity, halves the gate
  errors and multiplies every operation time by 1/√2. Generations 0 and 1 are too small to run
  this architecture (a gate zone cannot hold two patches), so every point is rejected; results start
  at generation 2, and generation 3 is a good place to start.
- `example_placeholder` holds illustrative values used by the tests. It is the default, so pass
  `--hardware` for real estimates.
- `old_configs/` holds earlier roadmap points that still load by name.

Every value carries its provenance and source. The rules and sources are in
[configs/hardware/README.md](https://github.com/hvermaQ/ion-estimator/blob/main/src/ion_estimator/configs/hardware/README.md). The files are plain YAML, so copy one and edit
it to describe other hardware (the [examples](#quick-start) show how to find a shipped file).

**Model** (`configs/model/`; pass the name, e.g. `--model roadmap`): the modelling choices. Start with
`roadmap`, which lets the solver choose the chip layout.

| File | Use |
|---|---|
| `default.yaml` | Used when `--model` is left out. One gate zone, cultivation as the magic-state factory; scans code distance and factory counts |
| `distillation.yaml` | The same with 15-to-1 distillation |
| `catalogue.yaml` | Every factory design; the frontier names the design at each point |
| `roadmap.yaml` | The tiled chip: scans tile count, factory placement and number, with the factory catalogue |
| `roadmap_tuned.yaml` | `roadmap.yaml` with the tuned syndrome-extraction interval |
| `random.yaml` | `default.yaml` with cultivation attempts and S corrections drawn at random, once per seed |
| `tiled*.yaml` | The tiled chip with one fixed placement (cultivation or 15-to-1; optional factory tiles) |

**Fitted values** (`configs/fits/`): with `--fits`, the estimator replaces its assumed error and
decoder parameters with values fitted from Stim simulations of its own circuits. These include the
logical error per round, the threshold penalty of transversal CNOTs, the decoder window, injection,
cultivation, erasure and the idle interval. The fits come from `sims/`
(see [sims/README.md](https://github.com/hvermaQ/ion-estimator/blob/main/sims/README.md)). Where several files exist for one fit, the newest
timestamped file is read first.

## Outputs

Each frontier point reports:
- physical qubits (peak and average, split by role) and the chip size;
- expected runtime and its lower bounds;
- the code distance and factory choices;
- the error terms against the budget;
- the share of time each bottleneck takes.

The JSON file also holds every scanned point and the reason a point was rejected.
[docs/inputs_outputs.md](https://github.com/hvermaQ/ion-estimator/blob/main/docs/inputs_outputs.md) lists every field.

## Batch runs

`runs/run_analyses.sh` runs many circuits × hardware files × models in the background and summarises
them in one folder per batch. See [runs/README.md](https://github.com/hvermaQ/ion-estimator/blob/main/runs/README.md).

## Simulations

`sims/` holds the Stim experiments behind `configs/fits/`, the code that fits them, and the raw counts
in `sims/results/`. They need extra packages; see [sims/README.md](https://github.com/hvermaQ/ion-estimator/blob/main/sims/README.md).

## Tests

```bash
pip install -e ".[test]"
python -m pytest                # unit, component and invariant tests (a few minutes)
python -m pytest -m e2e         # full estimates against tests/golden/ (over an hour)
python -m pytest -m slow        # the long counterexample search
```

[docs/testing.md](https://github.com/hvermaQ/ion-estimator/blob/main/docs/testing.md) describes the test levels. The simulation tests run in the
simulation environment: `python -m pytest sims/tests`.

## Repository layout

```
src/ion_estimator/              the estimator (lowering, scheduler, solver, factories, decoder, reports)
scripts/                        tools run from a clone: run_estimate.py, show_lowering.py, list_circuits.py
                                (the three commands), draw_chip.py, summarize_runs.py, compare_runs.py, ...
configs/                        hardware/, model/ and fits/ (a link into src/ion_estimator/)
circuits/                       example circuit files and the built-in library as JSON and OpenQASM
runs/                           batch runner and circuit lists
sims/                           Stim simulations, fitting code and raw counts
tests/                          tests by level, with reference outputs in tests/golden/
docs/                           design documentation
figures/                        figures used by the documentation
```

## Documentation

[docs/README.md](https://github.com/hvermaQ/ion-estimator/blob/main/docs/README.md) is the entry point: the machine model, how each logical gate runs,
the hardware parameters, factories, decoder, error model, scheduler, and the inputs and outputs.
[docs/roadmap.md](https://github.com/hvermaQ/ion-estimator/blob/main/docs/roadmap.md) lists the versions and what each one added.

## License

MIT; see [LICENSE](https://github.com/hvermaQ/ion-estimator/blob/main/LICENSE).
