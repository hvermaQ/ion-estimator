"""Sampling with sinter: tasks in, counted logical errors out, with a resumable results file.

Decoders (decision 68d), two families:

    matching             "pymatching" for one patch; "ordered" for patches joined by transversal CNOTs
                         (two matching passes, decoders.py); "correlated" for one patch with Y-type
                         faults (PyMatching's two-pass correlated matching, v1.9; not across CNOTs);
                         "heralded" for one patch with erasures (the same correlated matching on the
                         herald-split model, v1.7), "heralded_exact" its slow weight-0 reference
    belief propagation   "bposd", "bplsd", "belieffind": belief propagation followed by ordered
                         statistics, localized statistics or union-find (the `ldpc` package). They take
                         whole faults, so they also handle faults that fire more than two checks.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import sinter
import stim

RESULTS = Path(__file__).resolve().parent / "results"
MATCHING = ("pymatching", "ordered", "correlated", "heralded", "heralded_exact")
BP = ("bposd", "bplsd", "belieffind")
DECODERS = MATCHING + BP + ("none",)     # "none": no correction, for fully post-selected circuits


def custom_decoders() -> dict:
    from .decoders import Bp, CorrelatedMatching, HeraldedExact, NoCorrection, OrderedMatching
    return {"bposd": Bp("osd"), "bplsd": Bp("lsd"), "belieffind": Bp("find"), "ordered": OrderedMatching(),
            "correlated": CorrelatedMatching(), "heralded": CorrelatedMatching(), "heralded_exact": HeraldedExact(),
            "none": NoCorrection()}


def task(circuit: stim.Circuit, whole_faults: bool = False, postselect=None, lenient: bool = False,
         **metadata) -> sinter.Task:
    """`whole_faults`: give the decoder every fault whole, not split into pairs of checks. Needed where
    faults fire more than two checks (transversal CNOTs); plain matching cannot decode such a task.
    `postselect`: bit-packed mask of the detectors that discard a shot when they fire."""
    # heralded erasures (v1.7) need Stim's disjoint-error approximation; circuits without them are untouched
    kw = {"approximate_disjoint_errors": True} if "HERALDED_ERASE" in str(circuit) else {}
    dem = circuit.detector_error_model(**kw) if whole_faults else None
    if whole_faults:
        metadata = dict(metadata, faults="whole")
    elif lenient:
        # for matching on a circuit where a few faults do not split into pairs of checks: those are kept
        # whole and matching treats them approximately
        dem = circuit.detector_error_model(decompose_errors=True, ignore_decomposition_failures=True, **kw)
    elif kw:
        dem = circuit.detector_error_model(decompose_errors=True, **kw)
    return sinter.Task(circuit=circuit, detector_error_model=dem, postselection_mask=postselect, json_metadata=metadata)


def collect(tasks, decoders=("pymatching",), max_shots: int = 1_000_000, max_errors: int = 1000,
            name: str | None = None, workers: int | None = None, progress: bool = False,
            extra_decoders: dict | None = None) -> list[dict]:
    """Sample every task with every decoder until `max_errors` logical errors or `max_shots` shots.

    With `name`, counts are kept in sims/results/<name>.csv and a repeated call resumes from them.
    `extra_decoders`: further decoders by name (e.g. ordered matching restricted to pairs of patches).
    Returns one row per (task, decoder): the task's metadata plus decoder, shots, errors, discards
    (shots thrown away by post-selection; errors are counted among the kept shots) and seconds.
    """
    unknown = set(decoders) - set(DECODERS) - set(extra_decoders or {})
    if unknown:
        raise ValueError(f"unknown decoders {sorted(unknown)}")
    path = None
    if name:
        RESULTS.mkdir(exist_ok=True)
        path = RESULTS / f"{name}.csv"
    tasks = list(tasks)
    wanted = {json.dumps(t.json_metadata, sort_keys=True) for t in tasks}
    stats = sinter.collect(
        num_workers=workers or max(1, (os.cpu_count() or 2) - 1), tasks=tasks, decoders=list(decoders),
        custom_decoders={**custom_decoders(), **(extra_decoders or {})} if set(decoders) - {"pymatching"} else None,
        max_shots=max_shots,
        max_errors=max_errors, save_resume_filepath=path, print_progress=progress)
    # a results file may hold counts of other tasks (earlier settings); keep those asked for
    return [dict(s.json_metadata, decoder=s.decoder, shots=s.shots, errors=s.errors, discards=s.discards,
                 seconds=s.seconds)
            for s in stats if json.dumps(s.json_metadata, sort_keys=True) in wanted]


def collect_bp(tasks, decoder: str, budget_seconds: float = 300.0, max_shots: int = 300_000,
               max_errors: int = 1000, name: str | None = None, workers: int | None = None,
               progress: bool = False) -> list[dict]:
    """`collect` for a belief-propagation decoder, with the shots of each distance capped by time.

    These decoders slow down steeply with size (seconds per shot at d = 5 with CNOTs), so a fixed shot
    count cannot be afforded everywhere. Per distance, the decode time of one task is measured on a few
    shots and the cap set to `budget_seconds` of decoding per task (at least 200 shots, at most
    `max_shots`). Points that end with few errors carry wide error bars in the fits.
    """
    from .timing import decode_seconds
    by_d: dict = {}
    for t in tasks:
        by_d.setdefault(t.json_metadata.get("d"), []).append(t)
    rows = []
    for d, group in sorted(by_d.items(), key=lambda kv: (kv[0] is None, kv[0])):
        per_shot = decode_seconds(group[0].circuit, decoder, shots=20, whole_faults=True, repeats=1)
        cap = int(min(max_shots, max(200, budget_seconds / per_shot)))
        rows += collect(group, [decoder], cap, max_errors, name=name, workers=workers, progress=progress)
    return rows
