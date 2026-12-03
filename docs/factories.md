# Helper-state supply: magic states and Y states

T gates consume magic states; S gates consume Y states. Both are **helper patches**: made ahead of
use, held in stock, and used up by a gadget (see [logical_operations.md](logical_operations.md)).
This page describes v1.3 (design decisions 36, 38–47, 50; code in `factories.py`).

## A factory is a list of phases

A **phase** is a period in which the factory does one kind of thing with one size of patch.

| Field | Meaning |
|---|---|
| patches, distance | the patches live during the phase, and their code distance |
| rounds | how long the phase lasts |
| check | whether an attempt is checked at the end of the phase; a failed attempt starts again |
| error rule | how much of the patches' `p_L` reaches the state being made |
| CNOT layer | whether the phase opens with transversal CNOTs between its patches |

Every change of patch size or code is a phase of its own. Only the patches of the phase a factory is
running are **live** (rounds every sweep, room in the zone); a factory with nothing to make has none
(decision 46). Physical qubits are still the peak of live ions over the run.

**Factory patches visit the zone like data patches.** They sit in the factory's slots beside the zone
and take turns in it. A 16-patch factory on a zone of 4 patches needs 4 visits per sweep. Each patch
has its own idle clock, and each round's `p_L` uses that patch's own waiting time
([error_model.md](error_model.md)). A factory starting a state brings its patches into the zone and
pays that trip.

**Expected or drawn** (model config `factory_output`). Errors are always added, never drawn; only the
outcome of a check is.
- `expected`: each checked attempt lasts its mean time, rounds ÷ pass probability. If the inputs a
  run really had were worse than nominal, the patches stay live for the extra attempts.
- `random`: each attempt is drawn pass or fail; a failed attempt and its inputs are lost.

## The designs

Each is built for one data distance `d`.

**Injection error (decision 51b).** An injected T state has error `p_inject = c_inj · p_2q`, with
`c_inj` in the model config (`factory.c_inj`, default 1; Li 2015 reports about 0.4 for post-selected
injection). The two-qubit gates on the injected ion act before the code protects it, so they set the
error, not the one-qubit preparation. Hardware files no longer give `p_inject`.

### Injection only (decision 51)

One patch: a physical T state is injected and the patch grown to distance `d` over `growth_rounds`
rounds (5, the same placeholder as growing a distilled output). No check, no distillation. Its error
is `p_inject` plus the patch's `p_L` over those rounds. It passes the budget roughly when
`p_inject ≤ P_T / N_T`: on Apollo (`p_2q` = 10⁻⁴) up to about 33 T gates at `P_T` ≈ 3.3×10⁻³. Like
Azure's raw T states; a catalogue entry (`{design: injection}`), not a single-design `factory.type`.

### Cultivation

```
try (the small cultivation core, checked)  →  grow (a distance-d patch)
```

- **try**: `rounds_per_attempt` rounds; pass probability 1 / (expected attempts). A state that passes
  has the published error. The published figure assumes the core never waits; ours waits between
  visits, so each round of the attempt that passes also adds what waiting costs: the power law at the
  check distance with the idle term, minus the same without it. That is our assumption.
- **grow**: `escape_rounds` rounds in a distance-d patch, each adding that patch's `p_L`. Escape into
  a patch of our size is unpublished, so both round counts are choices.

Published figures at `p = 10⁻³` (used unscaled; a warning is printed when `p_2q` is more than a factor
2 away):

| Variant, check distance | Output error | Expected attempts | Core |
|---|---|---|---|
| Gidney–Shutty–Jones, 3 | ~3×10⁻⁶ | ~4 | 15 ions |
| Gidney–Shutty–Jones, 5 | ~2×10⁻⁹ | ~100 | a distance-d patch |
| Sahay et al. (arXiv:2509.05212), 3 | 7–13×10⁻⁷ | ~1.5 | 25 ions |
| Sahay et al., 5 | 10⁻⁹ | under 10 | 47 ions |

### 15-to-1 (Wan, arXiv:2410.17992v3)

15 noisy magic states in, 1 better one out, on 16 surface-code patches. The output is **patch 0**,
which the encoding entangles with the [[15,1,3]] block (patches 1–15).

| Step | Standard (Fig. 5) | Shrink-and-measure (Fig. 11) |
|---|---|---|
| encode | 4 steps of 3 rounds; each opens with a layer of transversal CNOTs | the same |
| consume | 3 rounds; 15 input patches, each with a CNOT onto its code patch | none: the 15 code patches are shrunk and measured with a faulty physical T |
| measure | 3 rounds, all 16 patches | 3 rounds |
| Y-basis readout | `⌊d_f/2⌋+2` rounds; only the 8 patches that need an S (half of 15, rounded up) and patch 0 stay | none |
| check | all four weight-8 X checks trivial; a failed run starts again | the same |
| grow | if the run's distance is below `d`: 5 rounds (`growth_rounds`, a placeholder) | the same |
| Input error | `p_inject` plus the input patches' own rounds | `p_inject` (the physical T) |

**CNOTs are meetings.** A transversal CNOT needs both patches in the zone together. In the round of
each encoding layer the 16 patches share visits two by two (8 pairs: an upper bound, a layer of the
published circuit may leave patches out); in the consume step each input shares a visit with its code
patch. Those visits pay the extra gate layer, and the round after the CNOT uses the lowered threshold,
as between data patches. A zone of 4 patches therefore needs 4 visits for one layer.

**Error rule** (decision 42).

```
pass probability ≈ 1 − Σ e_in − c_rej/c_out · (patch part)
error given pass ≈ 35·e_in³ + patch part
patch part       = c_out/16 × the p_L of the 16 patches, summed over the rounds actually run
```

`c_out` counts the patches whose logical errors reach the output unnoticed; `c_rej` those the check
catches (they cost time, not quality). Until they are derived from Wan's circuit (with the fitted error
models, v1.5) the bound is `c_out = 16`, `c_rej = 0`: every patch error ruins the output. This makes
distillation look worse than it is.

**Distance of a run** (decision 40): the smallest distance at which the run's patch part stays below
`35·e_in³`, at most `d`. `level_distances` in the model file overrides it, lowest level first. With the
`c_out = 16` bound the rule almost always returns `d`.

The paper's costs exclude injection attempts, output verification, decoder waiting and storage, and its
simulation takes transversal CNOTs as noiseless and instantaneous.

### Several levels (decisions 41, 44)

| Design | Lower units | Upper unit |
|---|---|---|
| `hybrid` | `k` cultivation units | one 15-to-1 |
| `two_level` | `k` 15-to-1 units | one 15-to-1 |
| `three_level` | `k` two-level units, each with its own `k_lower` 15-to-1 units | one 15-to-1 |

- Lower outputs are made at the upper run's distance and wait in a **buffer** (at most 15), each with
  its running error.
- **Collect, then run:** the upper unit runs once 15 inputs are in hand; its encoding starts early
  enough to finish as the 15th arrives. An input's waiting error is an input error, which the protocol
  suppresses to third order; a waiting upper patch would pass its errors straight to the output.
- Data takes only the top unit's output. Lower units work only for a state that has been ordered.

### Y states

One patch, `⌊d/2⌋+2` rounds, no check (Gidney, in-place Y basis). Its error is the patch's own `p_L`
over those rounds. Factories use no Y states.

## Where factories sit, and how many (v1.4)

Decision 57: placement is a scan variable (`scan.placement` in `configs/model/roadmap.yaml`).
*Distributed*: factories in every data tile, beside its zone (`per_tile` in the code), at least one
each. *Centralized*: all factories on `n_F` central tiles (`factory_tiles`), `n_F` = 1, 2, 4, fewer
than `G`; factories on one tile share its zone. `F_T` is the chip's total number of T factories,
spread evenly; `F_Y` stays per data tile. The older model files fix one placement and count `F_T` per tile. Each factory still makes its states one after another at its design's rate; `F_T` sets
how many work at once, and `k` how many lower units feed a multi-level design.

## Which design is used (decision 45)

- A model file names one design (`factory.type: cultivation` or `distillation` with `levels` 1–3), or
  lists a **catalogue** (`factory.catalogue`, see `configs/model/catalogue.yaml`). The single-design
  files are the default, so results stay comparable with other estimators.
- With a catalogue, designs are **pruned before scheduling**, per distance:
  1. by need: a state may carry at most `(ε − P_syn) / N_T`; a design whose best output (cheap
     formula, no waiting) is worse is dropped. Memory error is taken as zero here, so no design that
     could pass is dropped;
  2. by dominance: a design that is no smaller, no faster and no better than another survivor is
     dropped.
- Each point reports the design it used; dropped designs appear as rejected points with the reason.

## When a factory works (decision 38)

**Just in time** (`just_in_time: true`, the default). A unit starts a state only when the forecast
demand over its lead time exceeds the states in stock plus those in progress.

- **Lead time**: the rounds from an idle unit to one output (the mean, for drawn attempts).
- **Forecast**: the T gates among each data patch's next `L + 1` operations. A patch runs at most one
  operation per sweep, so that bounds what can be consumed within `L` sweeps, and no T gadget waits
  that continuous production would have served. For Y states: S gates in reach, open S corrections,
  and half of the T gadgets in reach (all of them with `s_correction_policy: always`).
- Factories go quiet in Clifford stretches and after the last T gate: fewer live patches, shorter
  sweeps.

`just_in_time: false` keeps every unit producing, as before v1.3.

## Stock

- A finished state joins the stock queue; the oldest state is used first.
- **Limit**: at most `max_stock` waiting states of each kind (per zone on the multi-zone chip). It is
  a design choice in the model file, not scanned. A finished state that finds the stock full stays in
  its factory, which cannot start another until it leaves; its rounds count either way.
- On the multi-zone chip a stored state takes a free slot near its zone when it is made (or delivered
  from a factory tile) and returns it when it is used. Factory and Y-preparation patches keep
  reserved slots next to the zone.
- There is no ranking between data and factory work: every live patch gets its round each sweep, so
  the rule is that needed work runs and unneeded work is not started (decision 47 as amended).

## In the error budget

Each consumed state's running error goes into `P_T` or `P_Y` ([error_model.md](error_model.md)).

## Open

- `c_out`, `c_rej`, the cultivation figures at our error rates, and the cost of growth: v1.5.
