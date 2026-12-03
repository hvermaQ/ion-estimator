"""L2 (sims): the 15-to-1 circuit and its fault counting."""

import stim
from sims.distill import CHECKS, N, OUTPUT, STEPS, classify, count, layer_pairs, skeleton, within


def test_encoding_is_four_layers_of_eight_cnots():
    for i in range(4):
        pairs = layer_pairs(i)
        assert len(pairs) == 8 and len({q for pair in pairs for q in pair}) == 16


def test_encoded_state_is_the_reed_muller_pair():
    prep = stim.Circuit(str(skeleton("I")).split("MX")[0])
    sim = stim.TableauSimulator()
    sim.do(prep)
    assert sim.peek_observable_expectation(stim.PauliString("X" * N)) == 1            # output paired with the code
    for u in CHECKS:
        x = stim.PauliString("".join("X" if within(v, u) else "_" for v in range(N)))
        assert sim.peek_observable_expectation(x) == 1 and x[OUTPUT] == 0             # a weight-8 check, off the output
        assert sum(1 for v in range(N) if within(v, u)) == 8


def test_checks_and_output_are_fixed_without_faults():
    for t_as in ("I", "S"):
        det, obs = skeleton(t_as).compile_detector_sampler().sample(20, separate_observables=True)
        assert not det.any() and not obs.any()


def test_a_bad_input_state_is_caught_and_an_output_error_is_not():
    for v in range(OUTPUT):
        assert classify("consume", v, "Z") == "rejected"          # one faulty T state: a Z error after its T gate
        assert classify("measure", v, "X") == "harmless"          # X before an X readout
    assert classify("measure", OUTPUT, "Z") == "harmful"          # nothing checks the output patch itself


def test_counts_replace_the_bounds():
    c = count()
    assert 0 < c.c_out < 2 and 8 < c.c_rej < 16                   # bounds in the estimator: 16 and 0
    assert all(v == OUTPUT for (_, v, _), k in c.table.items() if k == "harmful")
    for s in STEPS:
        assert abs(sum(c.by_step[s].values()) - 1) < 1e-12
