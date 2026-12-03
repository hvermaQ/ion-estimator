"""L1: fits.py, linking a run to the simulations' fit files."""

import warnings
from dataclasses import replace
import pytest
import yaml
from conftest import ROOT
from ion_estimator.config import ConfigError, load_hardware, load_model
from ion_estimator.fits import apply_fits, link, memory_fit
from ion_estimator.hardware import HardwareModel
from ion_estimator.library import build
from ion_estimator.report import header, summary_text
from ion_estimator.solver import estimate
import random
import shutil
from dataclasses import fields, replace
from ion_estimator import intervals
from ion_estimator.config import ConfigError, hardware_path, load_hardware, load_model
from ion_estimator.decoder import DecoderModel
from ion_estimator.factories import YStateSupply, make_factory
from ion_estimator.fits import link
from ion_estimator.intervals import (IntervalCurve, IntervalTable, assumed_tau_star, check_distances,
                                                load_interval_table)
from ion_estimator.lowering import lower
from ion_estimator.scheduler import schedule
from ion_estimator.tiled import schedule_tiled
import math
from ion_estimator.erasure import (ErasureTable, erasure_factor, load_erasure_table, loss_overheads,
                                              poisson_quantile)
from helpers import same

GEN2 = ROOT / "configs/hardware/gen2.yaml"

def _write_fit(folder, name="gen2", A=0.08, p_th=0.006, decoders=("pymatching", "bposd")):
    data = {"experiment": "memory", "noise": name, "provenance": {"date": "2026-11-14", "commit": "abc1234"},
            "decoders": {d: {"A": {"value": A * (1 + i), "err": 0.004}, "p_th": {"value": p_th, "err": 0.0002}}
                         for i, d in enumerate(decoders)}}
    (folder / f"memory_{name}.yaml").write_text(yaml.safe_dump(data))

WAITS = (0.0, 1e-3, 5e-3, 2e-2, 1e-1)

RATIOS = (1.0, 0.97, 1.3, 2.5, 9.0)          # 0.97: a short-wait point measured below 1 (sampling noise)

def write_table(path, ds=(3, 5), tau=0.01):
    lines = ["distances:"]
    for d in ds:
        lines += [f"  {d}:", f"    tau_star: {tau}", f"    waits: {list(WAITS)}", f"    ratio: {list(RATIOS)}"]
    path.write_text("\n".join(lines) + "\n")


@pytest.mark.decision(68)
def test_fitted_values_replace_the_assumed_ones_for_the_run_only(tmp_path):
    _write_fit(tmp_path)
    before = GEN2.read_text()
    hw = load_hardware(GEN2)
    linked = apply_fits(hw, tmp_path)
    assert (hw.values["A"], hw.values["p_th"], hw.fits) == (0.03, 0.01, "")       # the loaded config is untouched
    assert (linked.values["A"], linked.values["p_th"]) == (0.08, 0.006)
    assert linked.fits == "fitted (pymatching): A, p_th"
    for key in ("A", "p_th"):
        p = linked.params[key]
        assert p.provenance == "fitted" and "memory_gen2.yaml" in p.source and "pymatching" in p.source
        assert "assumed value was" in p.source
    assert {k: v for k, v in linked.values.items() if k not in ("A", "p_th")} == \
           {k: v for k, v in hw.values.items() if k not in ("A", "p_th")}
    m = HardwareModel.from_config(linked)
    assert (m.A, m.p_th) == (0.08, 0.006)
    assert GEN2.read_text() == before                                             # nothing is copied into the file


@pytest.mark.decision(68)
def test_decoder_is_chosen_by_name(tmp_path):
    _write_fit(tmp_path)
    assert apply_fits(load_hardware(GEN2), tmp_path, "bposd").values["A"] == pytest.approx(0.16)
    assert apply_fits(load_hardware(GEN2), tmp_path, "bposd").fits == "fitted (bposd): A, p_th"


@pytest.mark.decision(68)
def test_a_linked_run_never_falls_back_silently(tmp_path):
    hw = load_hardware(GEN2)
    with pytest.raises(ConfigError, match="no memory fit for gen2"):
        apply_fits(hw, tmp_path)
    _write_fit(tmp_path, decoders=("pymatching",))
    with pytest.raises(ConfigError, match="no fit for decoder 'bposd'"):
        apply_fits(hw, tmp_path, "bposd")
    _write_fit(tmp_path, p_th=1.5)
    with pytest.raises(ConfigError, match="not a usable value"):
        memory_fit(tmp_path, "gen2")


@pytest.mark.decision(68)
def test_results_say_which_values_were_used(tmp_path):
    _write_fit(tmp_path, A=0.03, p_th=0.01)                  # the assumed values, as a fit
    _write_fit(tmp_path, name="worse", A=0.3, p_th=0.004)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model = replace(load_model(ROOT / "configs/model/roadmap.yaml"), scan_d=(3, 5), scan_F_T=(1, 2), scan_F_Y=(1,))
        hw = load_hardware(GEN2)
        circ = build("t_ladder", n_t=20)
        assumed = estimate(circ, hw, model)
        same = estimate(circ, apply_fits(hw, tmp_path), model)
        worse = estimate(circ, apply_fits(replace(hw, base_name="worse"), tmp_path), model)
    assert assumed.error_values == "assumed" and same.error_values == "fitted (pymatching): A, p_th"
    assert header(same)["error_values"] == "fitted (pymatching): A, p_th"
    assert "error values: assumed" in summary_text(assumed)
    fig = lambda r: sorted((p.d, p.F_T, p.placement, p.P_fail) for p in r.points if p.accepted)   # noqa: E731
    assert fig(assumed) == fig(same)                         # equal values, equal results
    assert sum(p.accepted for p in worse.points) < sum(p.accepted for p in assumed.points)   # the values are used


@pytest.mark.decision(68)
def test_alpha_th_is_linked_when_its_fit_exists(tmp_path):
    _write_fit(tmp_path)
    hw, model = load_hardware(GEN2), load_model(ROOT / "configs/model/roadmap.yaml")
    hw1, m1 = link(hw, model, tmp_path)
    assert m1.alpha_th == model.alpha_th == pytest.approx(1 / 6)          # no CNOT fit yet: assumed, and said so
    assert hw1.fits == "fitted (pymatching): A, p_th; alpha_th, beta_dec, k, c_out, c_rej, c_inj (hook), c_Y assumed"
    cnot = {"decoders": {"ordered": {"alpha_th": {"value": 0.38, "err": 0.02}}, "bposd": {"alpha_th": {"value": 0.25}}}}
    (tmp_path / "cnot_gen2.yaml").write_text(yaml.safe_dump(cnot))
    hw2, m2 = link(hw, model, tmp_path)
    assert m2.alpha_th == 0.38 and hw2.fits == "fitted (pymatching): A, p_th, alpha_th; beta_dec, k, c_out, c_rej, c_inj (hook), c_Y assumed"   # matching = "ordered" here
    assert model.alpha_th == pytest.approx(1 / 6)                           # the loaded model is untouched
    _write_fit(tmp_path, decoders=("pymatching", "bposd"))
    assert link(hw, model, tmp_path, "bposd")[1].alpha_th == 0.25
    (tmp_path / "cnot_gen2.yaml").write_text(yaml.safe_dump({"decoders": {"ordered": {"alpha_th": {"value": -1}}}}))
    with pytest.raises(ConfigError, match="alpha_th is not a usable value"):
        link(hw, model, tmp_path)


@pytest.mark.decision(68)
def test_decode_time_takes_the_fitted_growth_and_keeps_the_assumed_speed(tmp_path):
    from ion_estimator.decoder import DecoderModel
    _write_fit(tmp_path)
    timing = {"decoders": {"ordered": {"joint_fit": {"alpha": 3.5e-9, "beta": 1.5}}, "pymatching": {"memory_fit": {"alpha": 6e-9, "beta": 0.6}}}}
    (tmp_path / "timing_gen2.yaml").write_text(yaml.safe_dump(timing))
    hw, model = load_hardware(GEN2), load_model(ROOT / "configs/model/roadmap.yaml")
    linked, _ = link(hw, model, tmp_path)
    assert linked.fits == "fitted (pymatching): A, p_th, beta_dec; alpha_th, k, c_out, c_rej, c_inj (hook), c_Y assumed"
    assert linked.values["beta_dec"] == 1.5 and linked.params["beta_dec"].provenance == "fitted"
    old, new = (DecoderModel.from_hardware(HardwareModel.from_config(h)) for h in (hw, linked))
    assert new.t_decode(9) == pytest.approx(old.t_decode(9))                 # same speed at d = 3, one patch
    assert new.t_decode(98) / old.t_decode(98) == pytest.approx((98 / 9) ** (1.5 - 1.2))   # grows faster beyond
    assert (new.t_comm, new.t_compute) == (old.t_comm, old.t_compute)
    assert hw.values["beta_dec"] == 1.2                                      # the loaded config is untouched


@pytest.mark.decision(68)
def test_window_and_distillation_counts_are_linked_when_their_fits_exist(tmp_path):
    _write_fit(tmp_path)
    hw, model = load_hardware(GEN2), load_model(ROOT / "configs/model/roadmap.yaml")
    (tmp_path / "tgadget_gen2.yaml").write_text(yaml.safe_dump({"decoders": {"ordered": {"k_needed": 2}}}))
    (tmp_path / "distill_15to1.yaml").write_text(yaml.safe_dump({"c_out": {"value": 0.75}, "c_rej": {"value": 10.75}}))
    linked, m = link(hw, model, tmp_path)
    assert (m.k, m.factory.c_out, m.factory.c_rej) == (2, 0.75, 10.75)
    assert (model.k, model.factory.c_out, model.factory.c_rej) == (3, 16.0, 0.0)          # the loaded model is untouched
    assert linked.fits == "fitted (pymatching): A, p_th, k, c_out, c_rej; alpha_th, beta_dec, c_inj (hook), c_Y assumed"
    (tmp_path / "tgadget_gen2.yaml").write_text(yaml.safe_dump({"decoders": {"ordered": {"k_needed": 0}}}))
    with pytest.raises(ConfigError, match="k_needed"):
        link(hw, model, tmp_path)


@pytest.mark.decision(68)
def test_c_inj_is_linked_from_the_chosen_injection_protocol(tmp_path):
    _write_fit(tmp_path)
    hw, model = load_hardware(GEN2), load_model(ROOT / "configs/model/roadmap.yaml")
    assert link(hw, model, tmp_path)[1].factory.c_inj == model.factory.c_inj == 1.0       # no fit: stays assumed
    fit = {"decoders": {"pymatching": {"hook": {"c_inj": {"value": 0.67}}, "corner": {"c_inj": {"value": 2.4}}}}}
    (tmp_path / "injection_gen2.yaml").write_text(yaml.safe_dump(fit))
    linked, m = link(hw, model, tmp_path)
    assert m.factory.c_inj == 0.67 and "c_inj (hook)" in linked.fits.split(";")[0]         # hook by default
    linked, m = link(hw, model, tmp_path, injection="corner")
    assert m.factory.c_inj == 2.4 and "c_inj (corner)" in linked.fits.split(";")[0]
    with pytest.raises(ConfigError, match="protocol"):
        link(hw, model, tmp_path, injection="li")


@pytest.mark.decision(68)
def test_y_state_error_takes_the_fitted_factor_and_keeps_its_time(tmp_path):
    from ion_estimator.factories import y_design
    _write_fit(tmp_path)
    hw, model = load_hardware(GEN2), load_model(ROOT / "configs/model/roadmap.yaml")
    assert link(hw, model, tmp_path)[1].factory.c_Y == 1.0                                 # no fit: stays assumed
    best = {3: 4.5, 5: 8.0, 7: 12.5}                                                       # assumed rounds 3, 4, 5
    (tmp_path / "ystate_gen2.yaml").write_text(yaml.safe_dump({"decoders": {"pymatching": {"rounds_equivalent_best": best}}}))
    linked, m = link(hw, model, tmp_path)
    assert m.factory.c_Y == pytest.approx((1.5 + 2.0 + 2.5) / 3) and "c_Y" in linked.fits.split(";")[0]
    h = HardwareModel.from_config(linked)
    one, two = y_design(h, 5), y_design(h, 5, m.factory.c_Y)
    assert two.p_out_nom == pytest.approx(2.0 * one.p_out_nom) and (two.cycle, two.lead) == (one.cycle, one.lead)


@pytest.mark.decision(71)
def test_link_reads_the_table_only_when_tuned(tmp_path):
    shutil.copy(ROOT / "configs/fits/memory_gen3.yaml", tmp_path / "memory_gen3.yaml")
    write_table(tmp_path / "interval_gen3.yaml")
    hw = load_hardware(hardware_path("gen3"))
    base = replace(load_model(ROOT / "configs/model/roadmap_tuned.yaml"), scan_d=(3, 5))
    _, m = link(hw, base, tmp_path)
    assert m.interval_table is not None and set(m.interval_table.curves) == {3, 5}
    _, m0 = link(hw, replace(base, round_interval="every_sweep"), tmp_path)
    assert m0.interval_table is None
    with pytest.raises(ConfigError):
        link(hw, replace(base, scan_d=(3, 5, 7)), tmp_path)


@pytest.mark.decision(72)
def test_link_needs_the_table_only_with_erasures(tmp_path):
    shutil.copy(ROOT / "configs/fits/memory_gen4.yaml", tmp_path / "memory_gen4.yaml")
    hw = load_hardware(hardware_path("gen4"))
    model = replace(load_model(ROOT / "configs/model/roadmap.yaml"), scan_d=(3, 5))
    _, m = link(hw, model, tmp_path)
    assert m.erasure_table is None
    values = dict(hw.values, p_erase=0.5 * hw.values["p_2q"])
    hw_e = replace(hw, values=values)
    with pytest.raises(ConfigError):
        link(hw_e, model, tmp_path)                                                 # no erasure table
    (tmp_path / "erasure_gen4.yaml").write_text(
        "distances:\n  3:\n    x: [0.0, 1.0]\n    factor: [1.0, 2.0]\n  5:\n    x: [0.0, 1.0]\n    factor: [1.0, 3.0]\n")
    _, m = link(hw_e, model, tmp_path)
    assert isinstance(m.erasure_table, ErasureTable)


# --- v1.9: correlated decoding (design decision 74c) ---------------------------------------------------------

@pytest.mark.decision(74)
def test_fit_files_are_read_newest_timestamp_first_then_the_plain_file(tmp_path):
    from ion_estimator.fits import fit_files
    for name in ("cnot_gen2.yaml", "cnot_gen2_20261124_090000.yaml", "cnot_gen2_20261201_120000.yaml",
                 "cnot_gen2_20261201_120000x.yaml", "cnot_gen20.yaml", "cnot_gen2_notes.yaml"):
        (tmp_path / name).write_text("decoders: {}\n")
    assert [f.name for f in fit_files(tmp_path, "cnot_gen2")] == [
        "cnot_gen2_20261201_120000x.yaml", "cnot_gen2_20261201_120000.yaml", "cnot_gen2_20261124_090000.yaml",
        "cnot_gen2.yaml"]
    assert fit_files(tmp_path, "ystate_gen2") == []


@pytest.mark.decision(74)
def test_correlated_takes_the_y_state_from_correlated_matching_and_the_rest_from_matching(tmp_path):
    _write_fit(tmp_path)                                          # memory: pymatching and bposd only
    hw, model = load_hardware(GEN2), load_model(ROOT / "configs/model/roadmap.yaml")
    (tmp_path / "cnot_gen2.yaml").write_text(yaml.safe_dump({"decoders": {"ordered": {"alpha_th": {"value": 0.38}}}}))
    (tmp_path / "tgadget_gen2.yaml").write_text(yaml.safe_dump({"decoders": {"ordered": {"k_needed": 2}}}))
    (tmp_path / "ystate_gen2.yaml").write_text(yaml.safe_dump(
        {"decoders": {"pymatching": {"rounds_equivalent_best": {3: 6.0, 5: 8.0}}}}))
    inj = {"decoders": {"pymatching": {"hook": {"c_inj": {"value": 0.67}}}}}
    (tmp_path / "injection_gen2.yaml").write_text(yaml.safe_dump(inj))
    # a v1.9 run: new timestamped files; the CNOT's holds ordered matching and BP-OSD (decision 74d)
    (tmp_path / "cnot_gen2_20261124_100000.yaml").write_text(yaml.safe_dump(
        {"decoders": {"ordered": {"alpha_th": {"value": 0.4}}, "bposd": {"alpha_th": {"value": 0.2}}}}))
    (tmp_path / "ystate_gen2_20261124_100000.yaml").write_text(yaml.safe_dump(
        {"decoders": {"correlated": {"rounds_equivalent_best": {3: 3.0, 5: 4.0}}}}))
    linked, m = link(hw, model, tmp_path, "correlated")
    assert m.alpha_th == 0.4                                      # ordered, from the newest file holding it
    assert m.k == 2                                               # ordered, from the v1.5 file
    assert m.factory.c_Y == pytest.approx(1.0)                    # correlated: 3/3 and 4/4, the assumed rounds
    assert m.factory.c_inj == 0.67 and linked.values["A"] == 0.08     # one patch: plain matching
    assert "decoder pymatching" in linked.params["A"].source
    assert linked.fits.startswith("fitted (correlated; ordered across CNOTs, pymatching for memory): "
                                  "A, p_th, alpha_th, k, ")
    plain = link(hw, model, tmp_path)[1]
    assert plain.alpha_th == 0.4                                  # the default reads the same CNOT section
    assert plain.factory.c_Y == pytest.approx((6 / 3 + 8 / 4) / 2)    # but plain matching's Y state
    assert link(hw, model, tmp_path, "bposd")[1].alpha_th == 0.2


@pytest.mark.decision(74)
def test_correlated_without_a_correlated_y_fit_leaves_c_y_assumed(tmp_path):
    _write_fit(tmp_path)
    hw, model = load_hardware(GEN2), load_model(ROOT / "configs/model/roadmap.yaml")
    (tmp_path / "ystate_gen2.yaml").write_text(yaml.safe_dump(
        {"decoders": {"pymatching": {"rounds_equivalent_best": {3: 6.0, 5: 8.0}}}}))
    linked, m = link(hw, model, tmp_path, "correlated")
    assert m.factory.c_Y == model.factory.c_Y                     # never plain matching's value in its place
    assert linked.fits.endswith("c_Y assumed")
