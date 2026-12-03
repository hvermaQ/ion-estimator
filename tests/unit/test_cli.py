"""L1: cli.py, the command-line tools (ion-estimate, ion-lowering, ion-circuits) and the scripts that call them."""

import json

import list_circuits
import run_estimate
import show_lowering
from conftest import ROOT
from ion_estimator import cli
from ion_estimator.library import CATALOGUE


def test_circuits_lists_every_builtin(capsys):
    assert cli.circuits_main([]) == 0
    out = capsys.readouterr().out
    assert all(f"  {name} " in out for name in CATALOGUE)


def test_lowering_prints_counts_and_ops(capsys):
    assert cli.lowering_main(["--circuit", "builtin:toffoli", "--ops"]) == 0
    out = capsys.readouterr().out
    assert out.startswith("toffoli: 3 qubits")
    assert "#0 " in out


def test_builtin_arguments_are_typed():
    assert cli._builtin_kwargs(["n=4", "theta=0.5", "kind=ripple"]) == {"n": 4, "theta": 0.5, "kind": "ripple"}


def test_estimate_writes_to_the_folder_it_is_given(tmp_path, capsys):
    assert cli.estimate_main(["--circuit", "builtin:toffoli", "--quiet"], outputs=tmp_path) == 0
    (out,) = tmp_path.glob("*.json")
    assert out.name == "toffoli__example_placeholder__default.json"
    assert json.loads(out.read_text())
    assert f"Written: {out}" in capsys.readouterr().out


def test_command_writes_to_outputs_in_the_current_folder(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    assert cli.estimate_main(["--circuit", "builtin:toffoli", "--quiet"]) == 0
    assert (tmp_path / "outputs" / "toffoli__example_placeholder__default.json").exists()


def test_scripts_call_the_cli(monkeypatch):
    """The scripts are wrappers; run_estimate.py keeps writing to outputs/ in the repository."""
    seen = {}
    monkeypatch.setattr(run_estimate, "estimate_main", lambda argv, outputs: seen.update(argv=argv, outputs=outputs) or 0)
    monkeypatch.setattr(show_lowering, "lowering_main", lambda argv: seen.update(lowering=argv) or 0)
    monkeypatch.setattr(list_circuits, "circuits_main", lambda argv: seen.update(circuits=argv) or 0)
    assert run_estimate.main(["--circuit", "builtin:toffoli"]) == 0
    assert show_lowering.main(["--circuit", "builtin:toffoli"]) == 0
    assert list_circuits.main([]) == 0
    assert seen == {"argv": ["--circuit", "builtin:toffoli"], "outputs": ROOT / "outputs",
                    "lowering": ["--circuit", "builtin:toffoli"], "circuits": []}
