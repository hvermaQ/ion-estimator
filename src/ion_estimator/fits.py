"""Linking a run to the simulations (design decision 68e).

A run uses either the values assumed in the hardware and model files (the default), or, when linked,
the values fitted by the offline Stim simulations and saved in ``configs/fits/``. Nothing is copied
into the config files: the fitted values replace the assumed ones for that run only, and the result
records which were used.

Linked so far, per hardware generation and decoder:

    memory_<hardware>.yaml   A and p_th of  p_L = A·(p/p_th)^((d+1)/2)      (sims/experiments/memory.py)
    cnot_<hardware>.yaml     α_th of  p_th,eff = p_th / (1 + α_th·x)         (sims/experiments/cnot.py)
    timing_<hardware>.yaml   β of  t_decode = α·N^β, joint decoding          (sims/experiments/timing.py)
    tgadget_<hardware>.yaml  the decode window k of the T gadget             (sims/experiments/tgadget.py)
    distill_15to1.yaml       c_out, c_rej of the 15-to-1 factory, any hardware (sims/experiments/distill.py)
    interval_<hardware>.yaml τ* and ratio(g) per d, read only with round_interval: tuned (decision 71;
                             sims/write_interval_table.py from experiment 11; required then)
    erasure_<hardware>.yaml  F(p_e/p_2q, d), read only when the hardware sets p_erase > 0 (decision 72;
                             sims/experiments/erasure.py; required then)

Decode time (decision 69f): the growth β is fitted; the speed stays assumed. The linked decode time
equals the assumed one for one patch at d = 3 (N = 9) and grows from there with the fitted β, so
α_linked = α·9^(β_assumed − β_fitted). ``t_comm`` and ``t_compute`` stay assumed.

The memory fit is required for a linked run. A later experiment's fit is used when its file exists;
until then that value stays assumed, and the result says so (``error_values``). The matching decoder
is called ``pymatching`` for one patch and ``ordered`` for patches joined by CNOTs; choosing
``pymatching`` selects both. Choosing ``correlated`` (v1.9, design decisions 74c, d) takes correlated
matching where it applies, the Y state (one patch, Y-type faults); ordered matching across CNOTs (CNOT,
T-gadget and joint-timing fits), where correlated matching loses distance; and plain matching for memory
and injection. The estimator reads the files only; it never imports Stim.

Files: ``<experiment>_<hardware>.yaml``, and from v1.9 also ``<experiment>_<hardware>_<date>_<time>.yaml``,
new files that never replace one already there. For one decoder, the newest timestamped file holding it
is read, else the plain file.
"""

from __future__ import annotations

import re
from dataclasses import replace
from pathlib import Path

import yaml

from .config import CONFIGS_DIR, ConfigError, HardwareConfig, ModelConfig, Param
from .erasure import load_erasure_table
from .intervals import check_distances, load_interval_table

DEFAULT_DIR = CONFIGS_DIR / "fits"
DEFAULT_DECODER = "pymatching"
# the decoder read across CNOTs: plain and correlated matching both mean ordered matching there (74d)
CNOT_DECODER = {"pymatching": "ordered", "correlated": "ordered"}
ONE_PATCH_DECODER = {"correlated": "pymatching"}   # memory and injection: plain matching (74c)


def fit_files(fits_dir: str | Path, name: str) -> list[Path]:
    """The files of fit ``name`` (e.g. ``cnot_gen3``) in the order they are read: timestamped files
    ``name_<date>_<time>.yaml``, newest first, then ``name.yaml``. Only those that exist."""
    folder = Path(fits_dir)
    pattern = re.compile(rf"{re.escape(name)}_\d{{8}}_\d{{6}}x*")
    stamped = sorted((f for f in folder.glob(f"{name}_*.yaml") if pattern.fullmatch(f.stem)),
                     key=lambda f: f.stem, reverse=True)
    plain = folder / f"{name}.yaml"
    return stamped + ([plain] if plain.exists() else [])


def _entry(fits_dir: str | Path, name: str, key: str) -> tuple[dict | None, Path]:
    """The section of decoder ``key`` in the first file of fit ``name`` that holds it, and that file;
    (None, the plain file's path) if none does."""
    for path in fit_files(fits_dir, name):
        decoders = (yaml.safe_load(path.read_text()) or {}).get("decoders") or {}
        if key in decoders:
            return decoders[key], path
    return None, Path(fits_dir) / f"{name}.yaml"


def memory_fit(fits_dir: str | Path, hardware: str, decoder: str = DEFAULT_DECODER) -> dict:
    """The memory fit of one hardware file and decoder: ``{"A": {value, err}, "p_th": {value, err}, ...}``."""
    decoder = ONE_PATCH_DECODER.get(decoder, decoder)
    path = Path(fits_dir) / f"memory_{hardware}.yaml"
    if not path.exists():
        raise ConfigError(f"no memory fit for {hardware}: {path} not found "
                          f"(run sims/experiments/memory.py --noise {hardware}, or run without fits)")
    data = yaml.safe_load(path.read_text()) or {}
    decoders = data.get("decoders") or {}
    if decoder not in decoders:
        raise ConfigError(f"{path}: no fit for decoder {decoder!r} (has: {sorted(decoders) or 'none'})")
    entry = dict(decoders[decoder])
    for key in ("A", "p_th"):
        v = (entry.get(key) or {}).get("value")
        if not isinstance(v, (int, float)) or not v > 0 or (key == "p_th" and not v < 1):
            raise ConfigError(f"{path}: {decoder}.{key} is not a usable value ({v!r})")
    entry["path"] = str(path)
    entry["provenance"] = data.get("provenance") or {}
    return entry


def apply_fits(hw: HardwareConfig, fits_dir: str | Path = DEFAULT_DIR,
               decoder: str = DEFAULT_DECODER) -> HardwareConfig:
    """The hardware config with ``A`` and ``p_th`` replaced by the fitted values (provenance ``fitted``).

    Raises if the fit file or the decoder is missing: a linked run never falls back to assumed values
    silently.
    """
    entry = memory_fit(fits_dir, hw.base_name or hw.name, decoder)
    prov = entry["provenance"]
    values, params = dict(hw.values), dict(hw.params)
    for key in ("A", "p_th"):
        v, err = float(entry[key]["value"]), entry[key].get("err")
        source = (f"{Path(entry['path']).name}: memory fit, decoder {ONE_PATCH_DECODER.get(decoder, decoder)}"
                  + (f", ± {float(err):.2g}" if err is not None else "")
                  + (f", {prov.get('date')}" if prov.get("date") else "")
                  + (f", commit {prov.get('commit')}" if prov.get("commit") else "")
                  + f"; assumed value was {hw.values[key]:g}")
        values[key] = v
        params[key] = Param(key, v, "", "fitted", source)
    return replace(hw, values=values, params=params, fits=f"fitted ({decoder}): A, p_th")


def cnot_fit(fits_dir: str | Path, hardware: str, decoder: str = DEFAULT_DECODER) -> float | None:
    """The fitted α_th of one hardware file and decoder, or None if that fit does not exist yet."""
    entry, path = _decoder_entry(fits_dir, f"cnot_{hardware}", decoder)
    if entry is None:
        return None
    v = (entry.get("alpha_th") or {}).get("value")
    if not isinstance(v, (int, float)) or v < 0:
        raise ConfigError(f"{path}: alpha_th is not a usable value ({v!r})")
    return float(v)


N_ANCHOR = 9      # one patch at d = 3: where linked and assumed decode times agree


def timing_fit(fits_dir: str | Path, hardware: str, decoder: str = DEFAULT_DECODER) -> float | None:
    """The fitted growth exponent β of joint decoding, or None if that fit does not exist yet."""
    entry, path = _decoder_entry(fits_dir, f"timing_{hardware}", decoder)
    fit = (entry or {}).get("joint_fit")
    if fit is None:
        return None
    beta = fit.get("beta")
    if not isinstance(beta, (int, float)) or not 0 < beta < 10:
        raise ConfigError(f"{path}: beta is not a usable value ({beta!r})")
    return float(beta)


def apply_timing(hw: HardwareConfig, beta: float, source: str) -> HardwareConfig:
    alpha0, beta0 = hw.values["alpha_dec"], hw.values["beta_dec"]
    alpha = alpha0 * N_ANCHOR ** (beta0 - beta)
    values, params = dict(hw.values), dict(hw.params)
    values["beta_dec"], values["alpha_dec"] = beta, alpha
    params["beta_dec"] = Param("beta_dec", beta, "", "fitted", f"{source}; assumed value was {beta0:g}")
    params["alpha_dec"] = Param("alpha_dec", alpha, "s", "computed",
                                f"assumed {alpha0:g} s rescaled so that t_decode at N = {N_ANCHOR} is unchanged (decision 69f)")
    return replace(hw, values=values, params=params)


def _decoder_entry(fits_dir: str | Path, name: str, decoder: str) -> tuple[dict | None, Path]:
    """The section of one decoder in fit ``name`` where patches are joined by CNOTs (plain matching is
    called ``ordered`` there), or None if no file holds it; see ``fit_files`` for which file is read."""
    return _entry(fits_dir, name, CNOT_DECODER.get(decoder, decoder))


def window_fit(fits_dir: str | Path, hardware: str, decoder: str = DEFAULT_DECODER) -> int | None:
    """The fitted decode window k of the T gadget, or None if that fit does not exist yet."""
    entry, path = _decoder_entry(fits_dir, f"tgadget_{hardware}", decoder)
    k = (entry or {}).get("k_needed")
    if k is None:
        return None
    if not isinstance(k, int) or not 1 <= k <= 50:
        raise ConfigError(f"{path}: k_needed is not a usable value ({k!r}); the gadget needs at least its buffer round")
    return k


def distill_fit(fits_dir: str | Path) -> tuple[float, float] | None:
    """(c_out, c_rej) from the 15-to-1 fault counting (the same for every hardware), or None."""
    path = Path(fits_dir) / "distill_15to1.yaml"
    if not path.exists():
        return None
    data = yaml.safe_load(path.read_text()) or {}
    c_out, c_rej = ((data.get(k) or {}).get("value") for k in ("c_out", "c_rej"))
    if not all(isinstance(v, (int, float)) and 0 <= v <= 16 for v in (c_out, c_rej)) or c_out + c_rej > 16:
        raise ConfigError(f"{path}: c_out, c_rej are not usable values ({c_out!r}, {c_rej!r})")
    return float(c_out), float(c_rej)


INJECTIONS = ("hook", "corner")     # injection protocols a linked run can take c_inj from
DEFAULT_INJECTION = "hook"


def injection_fit(fits_dir: str | Path, hardware: str, protocol: str = DEFAULT_INJECTION,
                  decoder: str = DEFAULT_DECODER) -> float | None:
    """The fitted c_inj (injected T-state error = c_inj x p_2q) of one protocol, or None if that fit
    does not exist yet. Injection is one patch: the decoder keeps its own name (correlated -> pymatching)."""
    if protocol not in INJECTIONS:
        raise ConfigError(f"injection protocol must be one of {', '.join(INJECTIONS)}, not {protocol!r}")
    path = Path(fits_dir) / f"injection_{hardware}.yaml"
    if not path.exists():
        return None
    decoders = (yaml.safe_load(path.read_text()) or {}).get("decoders") or {}
    entry = (decoders.get(ONE_PATCH_DECODER.get(decoder, decoder)) or {}).get(protocol)
    if entry is None:
        return None
    c = (entry.get("c_inj") or {}).get("value")
    if not isinstance(c, (int, float)) or not 0 < c < 100:
        raise ConfigError(f"{path}: c_inj of {protocol} is not a usable value ({c!r})")
    return float(c)


def ystate_fit(fits_dir: str | Path, hardware: str, decoder: str = DEFAULT_DECODER) -> float | None:
    """The fitted c_Y, or None if that fit does not exist yet: the Y operation's error in rounds of
    memory error, divided by the assumed floor(d/2)+2 rounds, averaged over the fitted distances
    (one factor for every d; with plain matching an upper figure, correlated matching being the
    decoder the published circuits were made for). The Y state keeps the decoder's own name."""
    entry, path = _entry(fits_dir, f"ystate_{hardware}", decoder)
    best = (entry or {}).get("rounds_equivalent_best")
    if not best:
        return None
    ratios = [r / (int(d) // 2 + 2) for d, r in best.items() if isinstance(r, (int, float))]
    if len(ratios) != len(best) or not all(0 < x < 100 for x in ratios):
        raise ConfigError(f"{path}: rounds_equivalent_best is not usable ({best!r})")
    return sum(ratios) / len(ratios)


def link(hw: HardwareConfig, model: ModelConfig, fits_dir: str | Path = DEFAULT_DIR,
         decoder: str = DEFAULT_DECODER, injection: str = DEFAULT_INJECTION) -> tuple[HardwareConfig, ModelConfig]:
    """Hardware and model configs of a linked run. ``hw.fits`` (reported as ``error_values``) names what
    was fitted and what stayed assumed. ``injection`` chooses the protocol c_inj is taken from."""
    hw = apply_fits(hw, fits_dir, decoder)
    name = hw.base_name or hw.name
    fitted, assumed = ["A", "p_th"], []

    def note(key: str, found: bool) -> bool:
        (fitted if found else assumed).append(key)
        return found

    alpha = cnot_fit(fits_dir, name, decoder)
    if note("alpha_th", alpha is not None):
        model = replace(model, alpha_th=alpha)
    beta = timing_fit(fits_dir, name, decoder)
    if note("beta_dec", beta is not None):
        hw = apply_timing(hw, beta, f"timing_{name}.yaml: joint decoding, decoder {decoder}")
    k = window_fit(fits_dir, name, decoder)
    if note("k", k is not None):
        model = replace(model, k=k)
    c = distill_fit(fits_dir)
    if note("c_out, c_rej", c is not None):
        model = replace(model, factory=replace(model.factory, c_out=c[0], c_rej=c[1]))
    c_inj = injection_fit(fits_dir, name, injection, decoder)
    if note(f"c_inj ({injection})", c_inj is not None):
        model = replace(model, factory=replace(model.factory, c_inj=c_inj))
    c_Y = ystate_fit(fits_dir, name, decoder)
    if note("c_Y", c_Y is not None):
        model = replace(model, factory=replace(model.factory, c_Y=c_Y))
    if model.round_interval == "tuned":
        # decision 71a, h: simulated + tuned reads the interval table; missing file or distance -> error
        table = load_interval_table(fits_dir, name)
        check_distances(table, model.scan_d)
        model = replace(model, interval_table=table)
        fitted.append(f"interval table {Path(table.path).name}")
    if hw.values.get("p_erase", 0.0) > 0:
        # decision 72: with erasures, a linked run reads the erasure factor table; missing file -> error
        et = load_erasure_table(fits_dir, name)
        x = hw.values["p_erase"] / hw.values["p_2q"]
        for d in model.scan_d:
            et.factor(x, d)                     # every scanned d and this x must be in the table
        model = replace(model, erasure_table=et)
        fitted.append(f"erasure table {Path(et.path).name}")
    label = decoder + ("; ordered across CNOTs, pymatching for memory" if decoder == "correlated" else "")
    text = f"fitted ({label}): " + ", ".join(fitted) + ("; " + ", ".join(assumed) + " assumed" if assumed else "")
    return replace(hw, fits=text), model
