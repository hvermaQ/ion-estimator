# Simulation plan (v1.5): Stim experiments and how they feed the estimator

What each experiment measures, how its fit enters the estimator, and how to run it ("How to run"
below). Design decision 65 defers the decoder questions
to these simulations and pins them on Stim; the ten experiments are listed in
[roadmap.md](roadmap.md) (v1.5 in detail) and repeated below.

## Principle

**The estimator never calls Stim.** Simulations run offline and produce fit files; the estimator reads
numbers from them, as it reads any config value today.

```
sims/  (new, separate package; needs stim, sinter and a decoder)
  noise.py       one ion noise model, built from a hardware file
  circuits/      Stim circuit builders: our QEC round, transversal CNOT, T gadget,
                 injection, 15-to-1, Y preparation
  run.py         sampling, with cached results
  fit.py         fits with error bars
        │ writes
        ▼
configs/fits/<name>.yaml     each value: number, error bar, provenance "fitted",
                             experiment, decoder, noise model, shots, git commit
        │ read by
        ▼
estimator (structure unchanged)
  hardware file  code:    A, p_th
  model file     gadgets: α_th, k
                 factory: c_inj, growth_rounds, c_out, c_rej, the cultivation table
```

Why this split:

- **Speed and dependencies.** The estimator stays fast and needs no new packages. Neither Stim nor a
  decoder is installed in its environment today.
- **Provenance.** Every fitted number is traceable to an experiment. `fitted` becomes a fourth
  provenance beside `measured`, `chosen` and `computed`.
- **One seam for the error formula.** All logical error goes through `p_logical(p, d, A, p_th)` in
  `qec.py`. If the simulations show the power law is the wrong shape, that is the one place to change.

## Where each fitted value enters the code

| Value | Meaning | Lives in | Used by | Today |
|---|---|---|---|---|
| `A`, `p_th` | logical error per patch per round, `A·(p/p_th)^((d+1)/2)` | hardware file, `code:` | `qec.p_logical` | 0.03, 0.01 (uniform noise, Fowler 2012) |
| idle term | how waiting enters the physical error, `p + t_idle/T2` | `qec.py` | both schedulers | assumed |
| `α_th` | threshold penalty per transversal CNOT in a round | model file, `gadgets:` | both schedulers | 1/6 (Zhou et al., neutral atoms) |
| `rounds_per_cnot` | rounds after a transversal CNOT | model file, `gadgets:` | both schedulers | 1 |
| `k` | rounds decoded before a T gadget's correction is known | model file, `gadgets:` | schedulers, `decoder.py` | 3 (Turner et al.) |
| patches decoded together | size of the joint decoding graph | `decoder.py` | reaction time | 2 |
| `c_inj` | injected T-state error per unit `p_2q` | model file, `factory:` | `factories.py` | 1 (chosen) |
| `c_Y` | Y-state error per unit of its `p_L` over `⌊d/2⌋+2` rounds | model file, `factory:` | `factories.py` | 1 (assumed) |
| `growth_rounds` | rounds to grow a state to distance d | model file, `factory:` | `factories.py` | 5 (chosen) |
| `c_out`, `c_rej` | how patch errors reach a 15-to-1 output, or are caught | model file, `factory:` | `factories.py` | 16, 0 (bounds) |
| cultivation table | output error and attempts per state | `factories.CULTIVATION_TABLE` | `factories.py` | published at p = 10⁻³, unscaled |
| Y-state error | error of in-place Y preparation | `factories.y_design` | `factories.py` | plain memory error |
| `α_dec`, `β_dec` | decode time, `α·N^β` | hardware file, `decoder:` | `decoder.py` | fit for single-patch memory |

## The experiments

Fits should cover `p_2q` from 10⁻⁵ to 10⁻³, since each generation has its own.

| # | Experiment | Fixes |
|---|---|---|
| 1 | Memory on our round (4 CNOT layers, ion noise) at d = 3, 5, 7, for a named decoder | `A`, `p_th` |
| 2 | The same with idle time between rounds and dephasing-biased idle noise | the idle term |
| 3 | Two patches with a transversal CNOT, decoded together | `α_th`; whether one round per CNOT suffices |
| 4 | Chains of transversal CNOTs across 3 or more patches | patches decoded together; error growth along the chain |
| 5 | The T gadget with its conditional S | the window `k` |
| 6 | Injection of a T state and growth to distance d | `c_inj`, `growth_rounds` |
| 7 | Wan's 15-to-1 on 16 patches | `c_out`, `c_rej` |
| 8 | Cultivation at each generation's error rate, with waiting between rounds | the cultivation table; the cost of waiting |
| 9 | Y-state preparation in place | its error over `⌊d/2⌋+2` rounds |
| 10 | Timing the decoder on experiments 3-5 | `α_dec`, `β_dec` for joint decoding |
| 11 | Memory with a wait `τ` before each round, over linear (`γ`) and quadratic (`f`) idle (decision 70) | the best interval `τ*`, its gain, a fitted law for the scheduler |

## Phases

Each phase ends with a fit file and a before/after estimate of one benchmark circuit, so the effect of
every new number on results is seen at once.

| Phase | Experiments | Output |
|---|---|---|
| 0. Set-up | memory under uniform noise | reproduces `A` ≈ 0.03 and `p_th` ≈ 0.01: the pipeline is proved before anything new is trusted |
| 1. Memory | 1, 2 | `A`, `p_th`, the idle term |
| 2. Gates | 3, 4 | `α_th`, rounds per CNOT, joint-decoding size |
| 3. T path | 5, 6, 9 | `k`, `c_inj`, `growth_rounds`, Y-state error |
| 4. Factories | 7, 8 | `c_out`, `c_rej`, the cultivation table per generation |
| 5. Timing | 10 | the decode-time fit |

Order within the list: 1 and 3 first (every result depends on them), then 5 and 6 (runtime, and the
injection-only design).

## What can be reused

- **Quanti** (`noise_qec`): a Stim memory experiment with idle and dephasing noise
  (`source/stim_memory.py`) and a result cache (`source/runcache.py`): most of experiments 1 and 2.
- **Cultivation:** the public Stim circuits of Gidney, Shutty and Jones (experiment 8).

## Limits to state with the results

1. **Stim simulates Clifford circuits only.** T states cannot be simulated directly; the standard
   workaround replaces the T state by a Clifford stand-in with the same error propagation. Fine for
   experiments 5-8, and an approximation to state.
2. **Low error rates cannot be sampled.** At `p_2q` = 10⁻⁴ and d = 7 the logical error is about 10⁻⁹
   per round. Fits are made at higher `p` and extrapolated, which is why the shape of the formula
   matters and why late generations lean on extrapolation.
3. **Joint decoding needs the right decoder.** Matching on the combined two-patch circuit is a workable
   first choice; a better decoder would change `α_th`.

Loss and leakage (heralded errors) are the step after these, as already planned for v1.5.

## Decisions (settled 2026-11-14, design decision 68)

1. **Package and environment:** code in `sims/`; environment `.venv-sims` in the outermost directory
   (stim, sinter, pymatching, ldpc), ignored by git.
2. **Noise model:** `p_2q` after two-qubit gates, `p_1q` after single-qubit gates, a Z error of
   `t / T2` for a wait of time `t`, measurement and reset error each equal to `p_2q`. Transport and
   cooling add waiting time only.
3. **Fits:** one per generation, with that generation's noise scaled by a common factor to where errors
   can be sampled, read back at its own rates. (Since decision 67 every gate error is a fixed multiple of
   `p_2q`; the generations differ in the idle share of a round, 3% of `p_2q` at generation 0, about 7% at 6.)
4. **Decoders:** matching and a hypergraph decoder (belief propagation with ordered statistics), both
   recorded; the estimator's default is chosen after the results.
5. **Fitted values:** an option of the main run reads the saved fit files; without it the run uses the
   values assumed in the hardware and model files, as now. This replaces the `fitted` provenance copied
   into config files described above.
6. **`p_logical` keeps the power law** (decision 69c).

Scope and methods of the experiments (design decision 69, 2026-11-14): matching decoders only at scale
for now; fits at d = 3, 5, 7, 9 and `p_2q` from 5e-4 to 4e-3; the idle weight and one round per CNOT stay
as the estimator has them; decode time takes the fitted growth and the assumed speed; CNOT chains as a
line and a fan-out of three patches; the T gadget with a basis-state stand-in; corner and hook
injection compared; published circuits for the Y state and for cultivation; fault counting for
15-to-1; loss and leakage in a later version.

## How to run (from `ion-estimator/`)

```
.venv-sims/bin/python -m pytest sims/tests                         # the simulation tests
.venv-sims/bin/python -m sims.experiments.memory --noise uniform   # set-up check
.venv-sims/bin/python -m sims.experiments.memory --noise gen3 --decoders pymatching bposd
.venv-sims/bin/python -m sims.experiments.memory --noise gen3 --wait-share 0.3   # experiment 2
.venv-sims/bin/python -m sims.experiments.cnot --noise gen3 --decoders ordered bposd
.venv-sims/bin/python -m sims.experiments.idle --noise gen3       # experiment 2: weight of idle error
.venv-sims/bin/python -m sims.experiments.timing --noise gen3     # experiment 10: decode time
.venv-sims/bin/python -m sims.experiments.tgadget --noise gen3    # experiment 5: decode window k
.venv-sims/bin/python -m sims.experiments.chain --noise gen3      # experiment 4: three patches, line and fan-out
.venv-sims/bin/python -m sims.experiments.distill                 # experiment 7: 15-to-1 fault counting (no noise)
.venv-sims/bin/python -m sims.experiments.injection --noise gen3  # experiment 6: corner, Li and hook injection
.venv-sims/bin/python -m sims.experiments.ystate --noise gen3     # experiment 9: in-place Y, published circuits
.venv-sims/bin/python -m sims.experiments.cultivation --noise gen3   # experiment 8: cultivation, first stage
.venv-sims/bin/python -c "from sims import published; [published.fetch(n) for n in published.RECORDS]"   # the published circuits
sims/run_fits.sh --plan                                               # list what a full run would do
sims/run_fits.sh                                                      # every experiment x noise x decoder, in the background
.venv-sims/bin/python -m sims.summarize_fits                       # configs/fits/summary.md
.venv-sims/bin/python -m sims.experiments.interval --plan --d 3 5 7 9   # experiment 11: the grid
sims/run_interval.sh                                                  # experiment 11 at gen3, d = 3-7 then 9
.venv-sims/bin/python -m sims.experiments.interval --noise gen0 --quick  # experiment 11: transfer check
sims/run_interval_all.sh                                              # experiment 11, d = 3-9, other generations
sims/run_interval_large.sh                                            # experiment 11, d = 7-15 at 4e-3, all generations (~12 h)
.venv-sims/bin/python -m sims.experiments.interval_plot configs/fits/interval_gen3_<time>.yaml  # the map
.venv-selene/bin/python -m sims.selene_check                      # experiment 11 on Selene against Stim
.venv-selene/bin/python -m pytest sims/tests/test_selene.py       # the Selene translation
.venv-sims/bin/python -m sims.write_interval_table --noise gen3 configs/fits/interval_gen3_<time>.yaml [...]
                                       # the table the tuned scheduler reads: configs/fits/interval_gen3.yaml
```

Experiment 11 writes a new `configs/fits/interval_<noise>_<time>.yaml` every run and never goes over an
earlier one; its figures go to `figures/interval/<fit file name>/`. The Selene environment
(`.venv-selene`, outermost directory): guppylang 1.1.1, selene-sim 0.3.2, stim 1.16, pymatching 2.4,
sinter, scipy, numpy, pyyaml, pytest; run with `PYTHONPATH=src`.

Counts are kept in `sims/results/` (not in git) and a repeated command resumes from them; fits are
written to `configs/fits/<experiment>_<noise>.yaml`. To use them in an estimate:

```
.venv/bin/python scripts/run_estimate.py --circuit builtin:toffoli --hardware gen3 --fits
runs/run_analyses.sh -n fitted -F configs/fits
runs/run_analyses.sh -n fitted_corner -F configs/fits -I corner   # c_inj from corner injection (default: hook)
runs/run_both.sh -n roadmap            # the batch on assumed values, then on fitted ones, then the comparison
.venv/bin/python scripts/compare_runs.py runs/results/<assumed run> runs/results/<fitted run>
```

## Decoders

| Name | What it is | Used for |
|---|---|---|
| `pymatching` | minimum-weight matching | memory (one patch) |
| `ordered` | two matching passes, in the order a transversal CNOT copies errors (`sims/decoders.py`) | patches joined by transversal CNOTs (decoder of record) |
| `correlated` | PyMatching's two-pass correlated matching: match, raise the likelihood of edges sharing a fault with a chosen edge, match again (v1.9) | one patch with Y-type faults: the Y state (decoder of record); refuses patches joined by CNOTs |
| `heralded` | correlated matching on the herald-split model of a circuit with erasures: the herald's edge is always chosen in pass 1, so pass 2 lowers the weight of the erased qubit's edges, per shot (v1.7, decision 72.2) | one patch with erasures (decoder of record, `sims/experiments/erasure.py`) |
| `heralded_exact` | matching with the erased qubits' edges set to weight 0 shot by shot; PyMatching rebuilds its graph each time (~1 ms/shot at d = 5, ~6 ms at d = 9) | reference for `heralded` in tests and small checks |
| `bposd` | belief propagation, then ordered statistics (`ldpc`); takes whole faults | both, d = 3 and 5; accurate, very slow |
| `bplsd` | belief propagation, then localized statistics (the same idea on small clusters) | both; about ten times faster than `bposd` |
| `belieffind` | belief propagation, then union-find on what is left | both; speed like `bplsd` |

The belief-propagation decoders are capped by time per task (`--bp-budget`, seconds of decoding), so
their shot counts, and hence error bars, depend on the distance.

Plain matching cannot decode transversal CNOTs: one fault fires checks in both patches. Ordered
matching uses the fact that the copying goes one way (X errors from control to target, Z errors from
target to control): it decodes the source patch alone, removes from the other patch what the chosen
faults copied there, and decodes the rest. Its approximation: two faults that look the same on the
source patch but differ on the other are told apart by likelihood only.

Correlated matching cannot decode transversal CNOTs either (v1.9, design decision 74d, found 2026-11-23).
A measurement error on the source patch in the round before the CNOT fires three checks: its own check in
two rounds, and the other patch's check after the CNOT, which is compared with the source's earlier
measurement. Three checks do not split into pairs; the lone one can only be an edge to the boundary, while
its true partner is the source's history, so matching may route it across the logical operator. Split per
patch, correlated matching got 30 of 901 single faults wrong at d = 3 and 2 of 5267 at d = 5 (Stim itself
cannot split 593 of them at d = 5); ordered matching gets none wrong. So the CNOT keeps ordered matching, and
v1.9 measures what it leaves behind against `bposd` at d = 3, 5. On one patch, correlated matching corrects
every single fault from d = 5; at d = 3 its second pass gets 4 to 6 wrong.

## Published circuits

Three experiments use circuits published with their papers, downloaded to `sims/external/` (not in
git; `sims/published.py` names the records and fetches them). Only their gates and annotations are
used: `sims/renoise.py` strips the authors' noise and applies ours operation by operation, with waits
charged per layer. The gate layout stays the authors' (a square grid), so the number of layers per
round is theirs. Limits: the in-place Y circuits are decoded with plain matching (the paper used a
correlated decoder); cultivation covers the first stage at d1 = 3 only, the second stage needing the
paper's own decoder.


