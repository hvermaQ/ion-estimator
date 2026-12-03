"""Loading the two config files: hardware (one roadmap point) and model (our modeling choices).

Every value in a config file carries a provenance (measured / chosen / computed) and a source, so a
result can always be traced back to where its inputs came from. A fourth provenance, ``fitted``, is
never written in a file: it marks a value replaced for one run by a simulation fit (``fits.py``). Values are kept as ``Param`` objects
for reporting; the models themselves get plain floats in SI units.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from .units import is_dimensionless, is_rate_unit, is_time_unit, to_per_second, to_seconds

PROVENANCES = {"measured", "chosen", "computed"}
# The hardware, model and fit files ship inside the package (``configs/`` at the repository root is a
# link to this folder), so they are found the same way from a clone and from an installed wheel.
CONFIGS_DIR = Path(__file__).resolve().parent / "configs"


@dataclass(frozen=True)
class Param:
    """One config value with its unit and provenance."""

    name: str
    value: Any
    unit: str
    provenance: str
    source: str

    def si(self) -> float:
        """The value in SI units (seconds for times)."""
        if is_time_unit(self.unit):
            return to_seconds(self.value, self.unit)
        if is_rate_unit(self.unit):
            return to_per_second(self.value, self.unit)
        if is_dimensionless(self.unit):
            return float(self.value)
        raise ValueError(f"{self.name}: unsupported unit {self.unit!r}")


class ConfigError(ValueError):
    pass


def _read_yaml(path: str | Path) -> dict:
    with open(path, encoding="utf-8") as fh:
        data = yaml.safe_load(fh)
    if not isinstance(data, dict):
        raise ConfigError(f"{path}: expected a mapping at top level")
    return data


def _param(section: dict, key: str, where: str, required: bool = True,
           default: Any = None) -> Param | None:
    """Read ``key`` from a config section as a Param.

    Accepts the full form ``{value, unit, provenance, source}`` or a bare scalar (treated as
    ``chosen``, dimensionless, no source).
    """
    if key not in section or section[key] is None:
        if required:
            raise ConfigError(f"{where}.{key} is missing")
        if default is None:
            return None
        return Param(key, default, "", "chosen", "default in code")
    raw = section[key]
    if isinstance(raw, dict):
        value = raw.get("value")
        if value is None:
            if required:
                raise ConfigError(f"{where}.{key} has no value (still to be sourced?)")
            if default is None:
                return None
            return Param(key, default, raw.get("unit", ""), "chosen", "default in code")
        unit = raw.get("unit", "") or ""
        prov = raw.get("provenance", "chosen")
        if prov not in PROVENANCES:
            raise ConfigError(f"{where}.{key}: provenance {prov!r} not in {sorted(PROVENANCES)}")
        return Param(key, value, unit, prov, raw.get("source", "") or "")
    return Param(key, raw, "", "chosen", "")


@dataclass(frozen=True)
class HardwareConfig:
    """Parsed hardware config: plain SI floats plus the Params they came from.

    One config is one layout variant (design decisions 27, 31, 33): ``G`` tiles (zones) on the chip,
    an int or ``"max"`` (enough tiles that each tile's patches fit in one visit), and ``crystal_ions``,
    the ions moved together through a junction (``None`` = the whole patch as one crystal). The file's
    brackets for both are kept in ``G_bracket`` and ``crystal_bracket``; ``hardware_variants`` expands
    them.
    """

    name: str
    description: str
    values: dict[str, float]
    params: dict[str, Param] = field(repr=False)
    base_name: str = ""
    G: int | str = 1
    crystal_ions: int | None = None
    G_bracket: tuple = (1,)
    crystal_bracket: tuple = (None,)
    generation: int | None = None       # roadmap generation (decision 52); None for other files
    fits: str = ""                      # "" = values assumed in the files; else e.g. "fitted (pymatching)" (decision 68e)

    def __getitem__(self, key: str) -> float:
        return self.values[key]


_HW_LAYOUT = {
    "machine": [("N_max", True), ("S", True), ("t_max", False)],
    "gates": [("p_1q", True), ("p_2q", True), ("t_1q", True),
              ("t_2q", True), ("t_reposition", True), ("t_measure", True), ("t_reset", True)],
    "transport": [("t_hop", True), ("t_split", True), ("t_merge", True),
                  ("t_junction_in", True), ("t_junction_out", True),
                  ("junctions_per_trip", False), ("t_cool", True)],
    "memory": [("T2", True)],
    "decoder": [("alpha_dec", True), ("beta_dec", True), ("t_comm", True), ("t_compute", True)],
    "code": [("A", True), ("p_th", True)],
    # v1.7 (decision 72): erasure, ion loss and leakage; absent = none (results as before)
    "loss": [("p_erase", False), ("loss_rate", False), ("t_reload", False), ("t_leak_detect", False)],
}


def _parse_G(x: Any, where: str) -> int | str:
    if isinstance(x, str) and x.strip().lower() == "max":
        return "max"
    try:
        g = int(x)
    except (TypeError, ValueError):
        raise ConfigError(f"{where}: G must be a positive integer or 'max', got {x!r}") from None
    if g < 1 or g != float(x):
        raise ConfigError(f"{where}: G must be a positive integer or 'max', got {x!r}")
    return g


def _parse_crystal(x: Any, where: str) -> int | None:
    if x is None or (isinstance(x, str) and x.strip().lower() == "patch"):
        return None
    try:
        c = int(x)
    except (TypeError, ValueError):
        raise ConfigError(f"{where}: crystal_ions must be a positive integer or 'patch', got {x!r}") from None
    if c < 1 or c != float(x):
        raise ConfigError(f"{where}: crystal_ions must be a positive integer or 'patch', got {x!r}")
    return c


def _bracket(raw: Any, default: list, parse, where: str) -> tuple[tuple, Param | None]:
    """A layout bracket: a scalar, a list, or {value: scalar|list, unit, provenance, source}."""
    if raw is None:
        return tuple(default), None
    meta = raw if isinstance(raw, dict) else {"value": raw}
    vals = meta.get("value")
    vals = vals if isinstance(vals, list) else [vals]
    parsed = []
    for v in vals:
        q = parse(v, where)
        if q not in parsed:
            parsed.append(q)
    prov = meta.get("provenance", "chosen")
    if prov not in PROVENANCES:
        raise ConfigError(f"{where}: provenance {prov!r} not in {sorted(PROVENANCES)}")
    return tuple(parsed), Param(where.split(".")[-1], list(parsed), meta.get("unit", "") or "", prov,
                                meta.get("source", "") or "")


def variant_name(base: str, G: int | str, crystal_ions: int | None) -> str:
    return f"{base}__G{G}_c{crystal_ions if crystal_ions is not None else 'patch'}"


def load_hardware(path: str | Path, G: int | str | None = None,
                  crystal_ions: int | str | None = "default") -> HardwareConfig:
    """Load one layout variant of a hardware file.

    With no ``G`` / ``crystal_ions`` given this is the v1.1 reference: ``G = 1`` and the whole patch
    as one crystal (or one ion per crystal for a legacy ``transport_scaling: per_ion`` file), under
    the file's own name. Any other choice gets the variant name ``<name>__G<G>_c<c>``.
    """
    data = _read_yaml(path)
    if "p_inject" in (data.get("gates") or {}):
        # decision 51b: injection error is c_inj x p_2q, set in the model config
        warnings.warn(f"{path}: gates.p_inject is ignored; injection error is factory.c_inj x p_2q "
                      "(model config, decision 51b)", stacklevel=2)
    params: dict[str, Param] = {}
    missing: list[str] = []
    for section_name, keys in _HW_LAYOUT.items():
        section = data.get(section_name) or {}
        for key, required in keys:
            try:
                p = _param(section, key, section_name, required=required,
                           default=1 if key == "junctions_per_trip" else None)
            except ConfigError as exc:
                missing.append(str(exc))
                continue
            if p is not None:
                params[key] = p
    if missing:
        raise ConfigError(f"{path}: hardware config incomplete:\n  " + "\n  ".join(missing))
    # legacy: transport_scaling per_crystal (whole patch) / per_ion (one ion per crystal)
    scaling = (data.get("transport") or {}).get("transport_scaling", "per_crystal")
    if scaling not in ("per_crystal", "per_ion"):
        raise ConfigError(f"{path}: transport_scaling must be per_crystal or per_ion")
    default_c = 1 if scaling == "per_ion" else None
    values = {k: p.si() for k, p in params.items()}

    layout = data.get("layout") or {}
    G_br, G_param = _bracket(layout.get("G"), [1], _parse_G, "layout.G")
    c_br, c_param = _bracket(layout.get("crystal_ions"), [default_c], _parse_crystal, "layout.crystal_ions")
    for prm in (G_param, c_param):
        if prm is not None:
            params[prm.name] = prm

    base = str(data.get("name", Path(path).stem))
    reference = G is None and crystal_ions == "default"
    if "G" not in layout and len(c_br) == 1:
        # a generation file (decision 55): one crystal size, a hardware limit; no tile bracket
        default_c = c_br[0]
    G_val = 1 if G is None else _parse_G(G, f"{path}: G")
    c_val = default_c if crystal_ions == "default" else _parse_crystal(crystal_ions, f"{path}: crystal_ions")
    return HardwareConfig(
        name=base if reference else variant_name(base, G_val, c_val),
        description=str(data.get("description", "")),
        values=values,
        params=params,
        base_name=base,
        G=G_val,
        crystal_ions=c_val,
        G_bracket=G_br,
        crystal_bracket=c_br,
        generation=int(data["generation"]) if data.get("generation") is not None else None,
    )


def hardware_path(name: str | Path, root: str | Path | None = None) -> Path:
    """A hardware file by path or by name: ``configs/hardware/<name>.yaml``, then the files moved aside
    in ``configs/hardware/old_configs/`` (the vendor roadmap files that predate the generations)."""
    p = Path(name)
    if p.suffix == ".yaml" and p.exists():
        return p
    base = Path(root) if root else CONFIGS_DIR / "hardware"
    for cand in (base / f"{p.stem}.yaml", base / "old_configs" / f"{p.stem}.yaml"):
        if cand.exists():
            return cand
    raise ConfigError(f"hardware config not found: {name}")


def model_path(name: str | Path, root: str | Path | None = None) -> Path:
    """A model file by path or by name: ``configs/model/<name>.yaml``."""
    p = Path(name)
    if p.suffix == ".yaml" and p.exists():
        return p
    cand = (Path(root) if root else CONFIGS_DIR / "model") / f"{p.stem}.yaml"
    if cand.exists():
        return cand
    raise ConfigError(f"model config not found: {name}")


def hardware_variants(path: str | Path) -> list[HardwareConfig]:
    """Every layout variant of a hardware file (decision 33): the v1.1 reference (G = 1, whole patch)
    first, then each (G, c) of the file's brackets. All carry variant names."""
    ref = load_hardware(path)
    combos = [(1, None)] + [(g, c) for g in ref.G_bracket for c in ref.crystal_bracket]
    seen, out = set(), []
    for g, c in combos:
        if (g, c) in seen:
            continue
        seen.add((g, c))
        out.append(load_hardware(path, G=g, crystal_ions="patch" if c is None else c))
    return out


@dataclass(frozen=True)
class FactoryConfig:
    """Magic-state factory choice. ``type`` is ``distillation`` or ``cultivation``."""

    type: str
    levels: int = 1                       # distillation: number of 15-to-1 levels (1-3)
    level_distances: tuple[int, ...] = ()  # distillation: distances of the lower levels
    variant: str = "sahay"                # cultivation: "sahay" or "gsj"
    check_distance: int = 3               # cultivation: 3 or 5
    rounds_per_attempt: float | None = None   # cultivation: rounds per attempt
    escape_rounds: float | None = None        # cultivation: rounds to escape into a distance-d patch
    growth_rounds: float = 5.0            # distillation: rounds to grow the output to the data distance
    c_out: float = 16.0                   # distillation: patch errors per round that reach the output (bound: all 16)
    c_rej: float = 0.0                    # distillation: patch errors per round that the check catches
    lower_units: int = 15                 # two-level designs: lower units feeding one upper unit
    c_inj: float = 1.0                    # injected T-state error = c_inj x p_2q (decision 51b)
    c_Y: float = 1.0                      # Y-state error = c_Y x (p_L over its floor(d/2)+2 rounds); time unchanged
    catalogue: tuple[dict, ...] = ()      # designs to scan (decision 45); empty: the single ``type``


@dataclass(frozen=True)
class ModelConfig:
    name: str
    error_budget: float
    factory: FactoryConfig
    rotation_synthesis: str                     # "ross_selinger" or "beverland"
    rounds_per_cnot: int
    n_buf: int
    k: int
    alpha_th: float
    max_stock_T: int
    max_stock_Y: int
    scheduling_policy: str
    s_correction_policy: str                    # "alternate" (expected value), "always" or "random"
    measure_all_at_end: bool
    scan_d: tuple[int, ...]
    scan_F_T: tuple[int, ...]
    scan_F_Y: tuple[int, ...]
    params: dict[str, Param] = field(repr=False)
    factory_output: str = "expected"            # "expected" (mean rounds) or "random" (drawn attempts)
    n_seeds: int = 1                            # runs per point when anything is random
    base_seed: int = 0
    # v1.2 tiled chip (design decisions 27-33)
    route_model: str = "flat"                   # "flat": v1.1 trip formula; "routed": routes on the tiled chip
    helper_placement: str = "per_tile"          # "per_tile" or "factory_tiles"
    placement_window: int | None = None         # upcoming operations used for placement; None = whole circuit
    scan_factory_tiles: tuple[int, ...] = (1,)  # factory tiles tried, with helper_placement = factory_tiles
    zone_residency: bool = True                 # patches in a zone's next visit stay in the zone (decision 34)
    just_in_time: bool = True                   # factories start a state only on forecast demand (decision 38)
    scan_synthesis_share: tuple[float, ...] = (0.1, 1 / 3, 0.5)   # P_syn / ε tried when rotations exist (decision 48)
    scan_tiles: tuple = ()                      # tile counts tried per point on the tiled chip; empty = 1, 4, 16, max
                                                # (decision 55), or the hardware variant's G when one was asked for
    scan_placement: tuple = ("per_tile",)       # placements tried (decision 57): per_tile = distributed,
                                                # factory_tiles = centralized on scan_factory_tiles tiles
    F_T_total: bool = False                     # F_T counts the chip's factories (decision 57), not per tile
    skip_dominated: bool = True                 # skip points whose floors are already beaten (decision 60)
    # how often an idle patch gets a round (decision 71, intervals.py)
    round_interval: str = "every_sweep"         # every_sweep (as before) or tuned
    round_interval_patches: str = "data"        # tuned: data, or data_and_stock (stored T and Y states too)
    round_interval_refresh: bool = True         # tuned: a gate on a patch that skipped waits one sweep
    interval_table: Any = field(default=None, repr=False, compare=False)   # set by fits.link (simulated + tuned)
    erasure_table: Any = field(default=None, repr=False, compare=False)    # set by fits.link when p_erase > 0 (v1.7)

    @property
    def randomised(self) -> bool:
        return self.s_correction_policy == "random" or self.factory_output == "random"


def _scalar(p: Param | None, default: Any = None) -> Any:
    return default if p is None else p.value


def load_model(path: str | Path) -> ModelConfig:
    data = _read_yaml(path)
    params: dict[str, Param] = {}

    def get(section: dict, key: str, where: str, default: Any = None, required: bool = False):
        p = _param(section, key, where, required=required, default=default)
        if p is not None:
            params[key] = p
        return _scalar(p, default)

    top = data
    eps = get(top, "error_budget", "model", required=True)
    if "budget_split" in top:
        raise ConfigError(f"{path}: budget_split is gone (decision 37: one budget for the scheduled errors); "
                          "set scan.synthesis_share for the synthesis total instead")

    f = top.get("factory") or {}
    ftype = f.get("type", "cultivation")
    if ftype not in ("distillation", "cultivation"):
        raise ConfigError(f"{path}: factory.type must be distillation or cultivation")
    factory = FactoryConfig(
        type=ftype,
        levels=int(get(f, "levels", "factory", default=1)),
        level_distances=tuple(int(x) for x in f.get("level_distances", []) or []),
        variant=str(f.get("variant", "sahay")),
        check_distance=int(get(f, "check_distance", "factory", default=3)),
        rounds_per_attempt=get(f, "rounds_per_attempt", "factory", default=None),
        escape_rounds=get(f, "escape_rounds", "factory", default=None),
        growth_rounds=float(get(f, "growth_rounds", "factory", default=5.0)),
        c_out=float(get(f, "c_out", "factory", default=16.0)),
        c_rej=float(get(f, "c_rej", "factory", default=0.0)),
        lower_units=int(get(f, "lower_units", "factory", default=15)),
        c_inj=float(get(f, "c_inj", "factory", default=1.0)),
        c_Y=float(get(f, "c_Y", "factory", default=1.0)),
        catalogue=tuple(dict(e) for e in (f.get("catalogue") or [])),
    )
    known = {"injection", "cultivation", "15to1", "15to1_shrink", "hybrid", "two_level", "three_level"}
    if ftype == "distillation" and not 1 <= factory.levels <= 3:
        raise ConfigError(f"{path}: distillation levels must be 1, 2 or 3")
    for entry in factory.catalogue:
        if entry.get("design") not in known:
            raise ConfigError(f"{path}: factory.catalogue design must be one of {sorted(known)}")
    uses_cultivation = ftype == "cultivation" or any(e["design"] in ("cultivation", "hybrid")
                                                     for e in factory.catalogue)
    if uses_cultivation and (factory.rounds_per_attempt is None or factory.escape_rounds is None):
        raise ConfigError(f"{path}: cultivation needs factory.rounds_per_attempt and escape_rounds")
    if not factory.c_inj > 0:
        raise ConfigError(f"{path}: factory.c_inj must be positive")
    if not factory.c_Y > 0:
        raise ConfigError(f"{path}: factory.c_Y must be positive")
    if not 1 <= factory.lower_units <= 15:
        raise ConfigError(f"{path}: factory.lower_units must be between 1 and 15")

    gadgets = top.get("gadgets") or {}
    stock = top.get("max_stock") or {}
    scan = top.get("scan") or {}

    def irange(x: Any, default: list[int]) -> tuple[int, ...]:
        if x is None:
            return tuple(default)
        if isinstance(x, dict):
            return tuple(range(int(x["min"]), int(x["max"]) + 1, int(x.get("step", 1))))
        return tuple(int(v) for v in x)

    s_policy = str(top.get("s_correction_policy", "alternate"))
    if s_policy not in ("alternate", "always", "random"):
        raise ConfigError(f"{path}: s_correction_policy must be alternate, always or random")
    f_output = str(top.get("factory_output", "expected"))
    if f_output not in ("expected", "random"):
        raise ConfigError(f"{path}: factory_output must be expected or random")
    r_interval = str(top.get("round_interval", "every_sweep"))
    if r_interval not in ("every_sweep", "tuned"):
        raise ConfigError(f"{path}: round_interval must be every_sweep or tuned (decision 71)")
    r_patches = str(top.get("round_interval_patches", "data"))
    if r_patches not in ("data", "data_and_stock"):
        raise ConfigError(f"{path}: round_interval_patches must be data or data_and_stock (decision 71b)")
    r_refresh = top.get("round_interval_refresh", True)
    if not isinstance(r_refresh, bool):
        raise ConfigError(f"{path}: round_interval_refresh must be true or false (decision 71d)")
    lay = top.get("layout_model") or {}
    route_model = str(lay.get("route_model", "flat"))
    if route_model not in ("flat", "routed"):
        raise ConfigError(f"{path}: layout_model.route_model must be flat or routed")
    helper_placement = str(lay.get("helper_placement", "per_tile"))
    if helper_placement not in ("per_tile", "factory_tiles"):
        raise ConfigError(f"{path}: layout_model.helper_placement must be per_tile or factory_tiles")
    win = lay.get("placement_window", "all")
    if isinstance(win, str) and win.strip().lower() == "all":
        placement_window = None
    else:
        try:
            placement_window = int(win)
        except (TypeError, ValueError):
            raise ConfigError(f"{path}: layout_model.placement_window must be 'all' or a positive integer") from None
        if placement_window < 1:
            raise ConfigError(f"{path}: layout_model.placement_window must be 'all' or a positive integer")

    # decision 57: placement is scanned. ``scan.placement`` lists the placements tried; without it the
    # legacy switch ``layout_model.helper_placement`` gives the single placement.
    names = {"distributed": "per_tile", "per_tile": "per_tile",
             "centralized": "factory_tiles", "factory_tiles": "factory_tiles"}
    raw_pl = scan.get("placement")
    if raw_pl is None:
        scan_placement = (helper_placement,)
    else:
        raw_pl = [raw_pl] if isinstance(raw_pl, str) else list(raw_pl)
        if not raw_pl or any(str(x) not in names for x in raw_pl):
            raise ConfigError(f"{path}: scan.placement values must be distributed or centralized")
        scan_placement = tuple(dict.fromkeys(names[str(x)] for x in raw_pl))
        helper_placement = scan_placement[0]
    if "zone_patches" in scan:
        raise ConfigError(f"{path}: scan.zone_patches is gone (decision 58: a smaller zone never lowers "
                          "qubits); each point reports the zone it used")

    syn_share = tuple(float(x) for x in scan.get("synthesis_share", [0.1, 1 / 3, 0.5]))
    if not syn_share or any(not 0 < x < 1 for x in syn_share):
        raise ConfigError(f"{path}: scan.synthesis_share values must lie strictly between 0 and 1")

    sampling = top.get("sampling") or {}
    n_seeds = int(get(sampling, "seeds", "sampling", default=20))
    if n_seeds < 1:
        raise ConfigError(f"{path}: sampling.seeds must be at least 1")

    return ModelConfig(
        name=str(top.get("name", Path(path).stem)),
        error_budget=float(eps),
        factory=factory,
        rotation_synthesis=str(top.get("rotation_synthesis", "ross_selinger")),
        rounds_per_cnot=int(get(gadgets, "rounds_per_cnot", "gadgets", default=1)),
        n_buf=int(get(gadgets, "n_buf", "gadgets", default=1)),
        k=int(get(gadgets, "k", "gadgets", default=3)),
        alpha_th=float(get(gadgets, "alpha_th", "gadgets", default=1 / 6)),
        max_stock_T=int(get(stock, "T", "max_stock", default=4)),
        max_stock_Y=int(get(stock, "Y", "max_stock", default=4)),
        scheduling_policy=str(top.get("scheduling_policy", "critical_path")),
        s_correction_policy=s_policy,
        measure_all_at_end=bool(top.get("measure_all_at_end", True)),
        scan_d=irange(scan.get("d"), [3, 5, 7, 9, 11]),
        scan_F_T=irange(scan.get("F_T"), [1, 2, 3, 4]),
        scan_F_Y=irange(scan.get("F_Y"), [1, 2, 3, 4]),
        params=params,
        factory_output=f_output,
        n_seeds=n_seeds if (s_policy == "random" or f_output == "random") else 1,
        base_seed=int(get(sampling, "base_seed", "sampling", default=0)),
        route_model=route_model,
        helper_placement=helper_placement,
        placement_window=placement_window,
        scan_factory_tiles=irange(scan.get("factory_tiles"), [1]),
        zone_residency=bool(top.get("zone_residency", True)),
        just_in_time=bool(top.get("just_in_time", True)),
        scan_synthesis_share=syn_share,
        scan_placement=scan_placement,
        F_T_total=bool(scan.get("F_T_total", raw_pl is not None)),
        skip_dominated=bool(scan.get("skip_dominated", True)),
        scan_tiles=tuple(v if str(v) == "max" else int(v) for v in (scan.get("tiles") or [])),
        round_interval=r_interval,
        round_interval_patches=r_patches,
        round_interval_refresh=r_refresh,
    )
