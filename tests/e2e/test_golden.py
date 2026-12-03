"""L4: full estimates reproduce the stored reference outputs (tests/golden/, golden_cases.py). Opt-in:
`pytest -m e2e` (about 80 minutes on one machine, the gen6 cases dominating). A difference is a changed result: inspect it with
scripts/update_golden.py and store it only when intended."""

import pytest

import golden_cases as G


@pytest.mark.parametrize("circ,kw,gen", G.cases(), ids=[G.case_name(*c) for c in G.cases()])
def test_estimate_matches_its_reference(circ, kw, gen):
    name = G.case_name(circ, kw, gen)
    old = G.load(name)
    if old is None:
        pytest.fail(f"no reference for {name}: run scripts/update_golden.py --write")
    diff = G.differences(old, G.compute(circ, kw, gen))
    assert not diff, f"{name} changed:\n  " + "\n  ".join(diff[:30])
