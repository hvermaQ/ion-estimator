"""Command-line tools. Installed as commands by pip, and called by the scripts in scripts/.

    ion-estimate   run the estimator on one circuit, hardware and model   (scripts/run_estimate.py)
    ion-lowering   show what a circuit becomes before scheduling           (scripts/show_lowering.py)
    ion-circuits   list the built-in circuits and other circuit inputs     (scripts/list_circuits.py)

The only difference between a command and its script is where results go by default: the command
writes to outputs/ in the current folder, the script to outputs/ in the repository.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ESTIMATE_DOC = """Run the estimator: scan (d, F_T, F_Y) for one circuit on one hardware roadmap point.

Examples:

    ion-estimate --circuit builtin:toffoli
    ion-estimate --circuit builtin:qft --arg n=4 --model distillation
    ion-estimate --circuit my_circuit.qasm --hardware gen3 --model roadmap --trace

Writes a JSON file with every point (and, with --trace, the full schedule of each frontier point)
to outputs/, and prints a summary of the Pareto frontier.
"""

LOWERING_DOC = """Show what a circuit becomes before scheduling: logical operation counts, synthesised rotations,
and (with --ops) the operation list with dependencies. Needs no hardware config.

    ion-lowering --circuit builtin:toffoli --ops
"""

CIRCUITS_DOC = """List the built-in circuits and the other circuit inputs the estimator accepts."""


def _estimate_args(argv: list[str] | None) -> argparse.Namespace:
    from .fits import DEFAULT_DECODER, DEFAULT_DIR, DEFAULT_INJECTION, INJECTIONS

    ap = argparse.ArgumentParser(description=ESTIMATE_DOC, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--circuit", required=True,
                    help="builtin:<name>, or a .json, .qasm (via Qiskit) or .ll (QIR) file")
    ap.add_argument("--arg", action="append", default=[],
                    help="keyword argument for a built-in circuit, e.g. n=4 (repeatable)")
    ap.add_argument("--hardware", default="example_placeholder",
                    help="hardware file: a name in configs/hardware/ (e.g. gen3) or a path (default example_placeholder)")
    ap.add_argument("--model", default="default",
                    help="model file: a name in configs/model/ (e.g. roadmap) or a path (default default)")
    ap.add_argument("--G", default=None, help="layout variant: number of tiles (an integer or 'max'); "
                    "default: the v1.1 reference, G = 1")
    ap.add_argument("--crystal-ions", default="default",
                    help="layout variant: ions moved together through a junction (an integer or 'patch'); "
                         "default: the whole patch")
    ap.add_argument("--out", default=None, help="output JSON path (default: outputs/<circuit>__<hw>__<model>.json)")
    ap.add_argument("--batch-dir", default=None,
                    help="batch folder (decision 63): write frontier/<circuit>/<name>.json and points/<job>.csv "
                         "there instead of one JSON with every point; needs --job")
    ap.add_argument("--job", default=None, help="job name inside a batch: <circuit tag>__<hardware>__<model>")
    ap.add_argument("--frontier-name", default=None, help="file name of the frontier file (default: the hardware name)")
    ap.add_argument("--fits", nargs="?", const=str(DEFAULT_DIR), default=None, metavar="DIR",
                    help="link the run to the simulations (decision 68e): use the fitted A, p_th and (where its fit "
                         "exists) alpha_th saved in DIR (default configs/fits) instead of the assumed values")
    ap.add_argument("--fit-decoder", default=DEFAULT_DECODER,
                    help=f"decoder whose fitted values are used with --fits (default {DEFAULT_DECODER}; "
                         "correlated: correlated matching for the Y state, ordered across CNOTs, plain for memory)")
    ap.add_argument("--fit-injection", default=DEFAULT_INJECTION, choices=INJECTIONS,
                    help=f"injection protocol whose fitted c_inj is used with --fits (default {DEFAULT_INJECTION})")
    ap.add_argument("--trace", action="store_true", help="include the schedule trace of frontier points")
    ap.add_argument("--quiet", action="store_true")
    return ap.parse_args(argv)


def _builtin_kwargs(pairs: list[str]) -> dict:
    out = {}
    for pair in pairs:
        key, _, val = pair.partition("=")
        try:
            out[key] = int(val)
        except ValueError:
            try:
                out[key] = float(val)
            except ValueError:
                out[key] = val
    return out


def estimate_main(argv: list[str] | None = None, outputs: Path | None = None) -> int:
    """ion-estimate. Without --out or --batch-dir the JSON goes to ``outputs`` (default ./outputs)."""
    from .circuit import load_circuit
    from .config import hardware_path, load_hardware, load_model, model_path
    from .fits import link
    from .report import summary_text, to_json, write_job
    from .solver import estimate

    args = _estimate_args(argv)
    circ = load_circuit(args.circuit, **_builtin_kwargs(args.arg))
    hw = load_hardware(hardware_path(args.hardware), G=args.G, crystal_ions=args.crystal_ions)
    model = load_model(model_path(args.model))
    if args.fits:
        hw, model = link(hw, model, args.fits, args.fit_decoder, args.fit_injection)

    def progress(i: int, n: int) -> None:
        if not args.quiet:
            print(f"\r  evaluating point {i}/{n}", end="", file=sys.stderr, flush=True)

    res = estimate(circ, hw, model, record_trace=args.trace, progress=progress)
    if not args.quiet:
        print(file=sys.stderr)
    if args.batch_dir:
        if not args.job:
            raise SystemExit("--batch-dir needs --job")
        out = write_job(res, args.batch_dir, args.job, args.frontier_name)
    else:
        base = Path(outputs) if outputs is not None else Path.cwd() / "outputs"
        out = Path(args.out) if args.out else base / f"{circ.name}__{hw.name}__{model.name}.json"
        to_json(res, out, include_trace=args.trace)
    print(summary_text(res))
    print(f"\nWritten: {out}")
    return 0


def lowering_main(argv: list[str] | None = None) -> int:
    """ion-lowering."""
    from .circuit import load_circuit
    from .lowering import lower

    ap = argparse.ArgumentParser(description=LOWERING_DOC, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--circuit", required=True)
    ap.add_argument("--arg", action="append", default=[], help="built-in circuit argument key=value")
    ap.add_argument("--eps-syn", type=float, default=0.01 / 3, help="total synthesis error budget")
    ap.add_argument("--synthesis", default="ross_selinger", choices=["ross_selinger", "beverland"])
    ap.add_argument("--ops", action="store_true", help="print every logical operation")
    args = ap.parse_args(argv)
    kwargs = {}
    for pair in args.arg:
        k, _, v = pair.partition("=")
        kwargs[k] = int(v) if v.lstrip("-").isdigit() else v
    circ = load_circuit(args.circuit, **kwargs)
    lc = lower(circ, args.eps_syn, args.synthesis)
    print(f"{circ.name}: {circ.n_qubits} qubits, {len(circ.gates)} input gates -> {len(lc.ops)} logical ops")
    for key, val in sorted(lc.counts.items()):
        print(f"  {key:22s} {val}")
    print(f"  rotations needing synthesis: {lc.n_rotations}, T per rotation: {lc.t_per_rotation}")
    if args.ops:
        for op in lc.ops:
            print(f"  #{op.id:<5d} {op.kind:7s} patches={op.patches} deps={op.deps} ({op.origin})")
    return 0


def circuits_main(argv: list[str] | None = None) -> int:
    """ion-circuits."""
    from .library import CATALOGUE

    argparse.ArgumentParser(description=CIRCUITS_DOC).parse_args(argv)
    print("Built-in circuits (use --circuit builtin:<name>, arguments with --arg key=value):")
    for name, (_, desc) in CATALOGUE.items():
        print(f"  {name:15s} {desc}")
    print("\nOther inputs:")
    print("  <file>.json   gate list, see src/ion_estimator/circuit.py")
    print("  <file>.qasm   OpenQASM 2 or 3, read through Qiskit")
    print("  <file>.ll     QIR base profile (text)")
    print("  Qiskit QuantumCircuit objects: ion_estimator.qiskit_adapter.from_qiskit")
    return 0
