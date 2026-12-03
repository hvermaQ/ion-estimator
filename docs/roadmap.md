# Roadmap

| Version | Adds | Output |
|---|---|---|
| **v1.1** | One zone, patch visits, in-zone DAG scheduling, transversal gates, factories | Qubits and runtime for small circuits |
| **v1.2** | Multiple zones with shelves, lockstep gate and move phases, patches crossing junctions (built 2026-11-11: `layout.py`, `placement.py`, `tiled.py`; design decisions 27–33) | The same, for larger machines with traffic |
| **v1.3** (built 2026-11-12) | Model refinements, design decisions 35–50: per-patch idle time; helper error carried per state and booked at consumption; one budget with a scanned synthesis total; factories as phases (Wan's 15-to-1 with its CNOTs as meetings, hybrid, two and three levels, a design catalogue), footprint by phase, just-in-time production; blueprint and chip figure per frontier point | The same outputs with fewer overcounts, plus a blueprint; results change, so batches are rerun |
| **v1.4** | Inputs and outputs for reporting, design decisions 51–63: injection-only design and `p_inject = c_inj·p_2q` (built 2026-11-13); hardware as generations 0-6 of a rule-based roadmap (zone × 2, `p_2q` × 1/2, times × 0.71 per generation, crystal × 2 every two), chip chosen per circuit, placement and total factory count scanned, no zone-size scan, points skipped by bounds, outputs with peak and average qubits, chip size and qubit profiles, a new batch layout (built 2026-11-13; the per-circuit plot and notebooks come later) | Per circuit: the first generation it runs in, and its frontier per generation |
| **v1.5** | Fitted noise with Stim (details below): `A`, `p_th` and `α_th` from our own round and transversal-CNOT gadget, cultivation rerun at our error rates (loss and leakage moved to v1.7) | Error figures and reaction times tied to an ion noise model rather than uniform `p_2q` |
| **v1.6** | Non-trivial syndrome-extraction interval (design decisions 70-71, built 2026-11-23): an idle patch skips rounds while the time since its last round is below `τ*` (experiment 11's table, or the assumed formula), its next round charged for the whole gap; `round_interval: tuned`, every sweep stays the default ([scheduler.md](scheduler.md)) | Lower memory error and fewer zone visits for idle patches; a tuned batch against its every-sweep twin |
| **v1.7** | Erasure and leakage (named 2026-11-23, design decision 72; see below): heralded errors in the fitted `p_L`, runtime and reservoir overheads of ion loss | Error figures and overheads under ion loss and leakage |
| **v1.8** | Tests at several levels for every routine, and end to end (decision 73, built 2026-11-23; docs/testing.md) | Confidence in each routine and in whole runs |
| **v1.9** | Correlated decoding (design decision 74, built 2026-11-23, nothing run): the one round per CNOT the schedulers assume (decision 10), ordered matching against BP-OSD on the joint error model; the Y state's rounds under PyMatching's correlated matching (which does not apply across CNOTs, 74d) against plain matching and BP-OSD; new timestamped fit files; `--fit-decoder correlated` ([decoder.md](decoder.md)) | Transversal-gate and Y-state figures measured under joint decoders rather than assumed |

## What v1 includes

Everything in [architecture.md](architecture.md) through [inputs_outputs.md](inputs_outputs.md), including
the ten additions from a review of other estimators: transport that
depends on d and machine size, a machine size limit, a decoder time model, multi-level distillation and
injection error, a helper stock cap, single-qubit layers in the round, a scheduling policy, lower
bounds, time profiles and trace, and qubit and error breakdowns.

**Not in v1:** circuit optimization (the circuit runs as written), limited in-zone parallelism, and
measurement and reset error rates.

## v1.5 in detail (planned 2026-11-11)

1. **Stim fits.** Memory experiments on our round (4 CNOT layers, idle error over a sweep, readout and
   reset error) at d = 3, 5, 7 give `A` and `p_th`; the same with a transversal CNOT and the `k`-round
   window gives `α_th` (now borrowed from Zhou et al.'s atom model); Gidney's public cultivation
   circuits rerun at our error rates replace the table published at p = 10⁻³. Each value enters the
   config labelled `fitted`.
   The same simulations settle the decoder questions deferred by design decision 65: the fits are for a
   named decoder; how many patches must be decoded together after several transversal CNOTs and
   whether one round per CNOT then suffices; the window `k` the T gadget needs; and the decode time of
   joint decoding. Until then the decoder model and its values are assumptions.

   How the experiments feed the code, the phases and the limits: [simulation_plan.md](simulation_plan.md).

   **The Stim experiments (listed 2026-11-13; none started).** Each replaces a value the model borrows or
   bounds today. Fits should cover `p_2q` from 10⁻⁵ to 10⁻³, since each generation has its own.

   | # | Experiment | Fixes | Used today |
   |---|---|---|---|
   | 1 | Memory on our round (4 CNOT layers, ion noise) at d = 3, 5, 7, for a named decoder | `A`, `p_th` | 0.03, 0.01 (uniform noise, Fowler 2012) |
   | 2 | The same with idle time between rounds and dephasing-biased idle noise | whether waiting enters as `p + t_idle/T2` | assumed |
   | 3 | Two patches with a transversal CNOT, decoded together | `α_th`; whether one round per CNOT suffices | 1/6, 1 round (Zhou et al., neutral atoms) |
   | 4 | Chains of transversal CNOTs across 3 or more patches | how many patches must be decoded together; error growth along the chain | 2 patches |
   | 5 | The T gadget with its conditional S | the window `k` | 3 (Turner et al.) |
   | 6 | Injection of a T state and growth to distance d | `c_inj`, growth rounds | 1, 5 rounds (chosen) |
   | 7 | Wan's 15-to-1 on 16 patches | `c_out`, `c_rej` | 16, 0 (bounds) |
   | 8 | Cultivation at each generation's error rate, with waiting between rounds | output error, attempts per state, cost of waiting | table at p = 10⁻³, unscaled |
   | 9 | Y-state preparation in place | its error over `⌊d/2⌋+2` rounds | plain memory error |
   | 10 | Timing the decoder on experiments 3-5 | decode time for joint decoding | fit for single-patch memory |

   Order: 1 and 3 first (every result depends on them), then 5 and 6 (runtime, and the injection-only
   design). To choose before starting: the decoder, and whether it supports joint decoding of gates;
   the ion noise model (gate, measurement, reset and idle error per operation).

Decided 2026-11-14 (design decision 69): items 2 and 3 below move out of v1.5 to a later version, named
v1.7 on 2026-11-23 (v1.6 is the syndrome-extraction interval).

Direction for v1.7 (2026-11-23; no decisions yet), three aspects kept apart:
- *Error:* heralded decoding changes the logical error per round; `p_L(p_2q, p_e, d)` from simulations of
  memory, transversal CNOTs and idling with assumed loss and leakage rates, or a table over them. It enters
  the scheduler through the fitted `p_L`, so the budget needs no new term. Smaller than treating the same
  events as unknown errors, larger than no loss. If a reload takes many rounds the patch runs with a hole
  (about distance d − 1) meanwhile, so `t_reload / t_round` may be a simulation input; leakage adds a
  detection latency (to `t_reaction`).
- *Time:* possibly outside the scheduler, as errors are not propagated either: with `n = λ·N·T` expected
  losses per run, runtime between `T` (losses off the critical path) and `T + n·t_reload` (all on it, one
  after another); events drawn in the scheduler only if that bracket is wide. Needs thinking.
- *Qubits:* a fixed overhead outside the scheduler, by the same argument: spare reservoir ions per tile,
  sized by a Poisson quantile of losses per tile over `T`, not the mean.

2. **Loss and leakage, heralded.** A heralded error (erasure) has a known location: distance d corrects
   d − 1 of them but only (d − 1)/2 unknown errors, so `p_L` becomes a function of both rates, fitted
   with Stim's heralded channels. Detecting leakage costs extra steps or latency before decoding; that
   time enters `t_reaction`.
3. **Loss events in the schedule.** A loss rate per ion per round and a reload time `t_reload` (from a
   local reservoir) in the hardware config. First the expected cost (rate × cost per event); then
   events drawn per seed with the existing random-draw machinery, the affected patch waiting for the
   reload and its decoding window extended. Open question: does a lost ion stall only its patch or the
   whole zone?

## Why the surface code

The surface code is chosen for understanding, tractability and comparison with other estimators. The
scheduler's input is generic: groups of qubits that
must meet, with dependencies, never assuming patches or pairs.

## Excluded

Lattice surgery and PSSPC (Azure's Pauli-based model). They are studied only as background.
