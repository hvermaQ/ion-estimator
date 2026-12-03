"""The published circuits used by the simulations, as downloaded into sims/external/ (not in git).

    hook_injection   Gidney, "Cleaner magic states with hook injection" (2023), Zenodo record 7575030
    inplace_y        Gidney, "Inplace Access to the Surface Code Y Basis" (2023), Zenodo record 7487893
    cultivation      Gidney, Shutty, Jones, "Magic state cultivation: growing T states as cheap as CNOT
                     gates" (2024), Zenodo record 13777072

Each record's `circuits.zip` is unpacked into sims/external/<name>/circuits. The files are Stim
circuits named by their parameters ("r=5,d=5,p=0.001,...,b=Y,rb=0,q=53.stim"); only their gates and
annotations are used, the noise being replaced by ours (renoise.py). `fetch()` downloads them.
"""

from __future__ import annotations

import subprocess
import zipfile
from pathlib import Path

import numpy as np
import stim

EXTERNAL = Path(__file__).resolve().parent / "external"
RECORDS = {"hook_injection": 7575030, "inplace_y": 7487893, "cultivation": 13777072}


def fetch(name: str) -> Path:
    """Download and unpack one record's circuits (a plain download from zenodo.org)."""
    folder = EXTERNAL / name
    folder.mkdir(parents=True, exist_ok=True)
    archive = folder / "circuits.zip"
    if not archive.exists():
        url = f"https://zenodo.org/api/records/{RECORDS[name]}/files/circuits.zip/content"
        subprocess.run(["curl", "-sSL", "-m", "600", "-o", str(archive), url], check=True)
    if not (folder / "circuits").exists():
        with zipfile.ZipFile(archive) as z:
            z.extractall(folder / "circuits")
    return folder / "circuits"


def _params(path: Path) -> dict:
    return dict(kv.split("=", 1) for kv in path.stem.split(",") if "=" in kv)


def index(name: str) -> list[tuple[dict, Path]]:
    folder = EXTERNAL / name / "circuits"
    if not folder.exists():
        raise FileNotFoundError(f"{folder} is missing: run sims.published.fetch('{name}')")
    return [(_params(p), p) for p in sorted(folder.rglob("*.stim"))]


def find(name: str, folder: str | None = None, **want) -> Path:
    """The one circuit of a record whose file name carries the given parameters (values as strings or
    numbers). `folder`: a sub-folder name the path must contain."""
    hits = [p for params, p in index(name)
            if all(str(v) == params.get(k) for k, v in want.items()) and (folder is None or folder in p.parts)]
    if len(hits) != 1:
        raise LookupError(f"{name}: {len(hits)} circuits match {want}" + (f" in {folder}" if folder else ""))
    return hits[0]


def load(name: str, folder: str | None = None, **want) -> stim.Circuit:
    return stim.Circuit.from_file(str(find(name, folder, **want)))


def postselection_mask(circuit: stim.Circuit, flagged=None) -> np.ndarray:
    """Bit-packed mask of the detectors that discard a shot. `flagged`: a test on a detector's
    coordinates; None selects every detector (full post-selection)."""
    coords = circuit.get_detector_coordinates()
    mask = np.zeros(circuit.num_detectors, dtype=np.uint8)
    for k in range(circuit.num_detectors):
        if flagged is None or flagged(coords.get(k, [])):
            mask[k] = 1
    return np.packbits(mask, bitorder="little")


def hook_flag(coords) -> bool:
    """Hook-injection record: post-selected detectors carry a fourth coordinate 999."""
    return len(coords) >= 4 and coords[3] == 999
