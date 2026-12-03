# Logical operations

How each logical gate runs on the machine, and what it costs. Decision numbers refer to
the design log ([README.md](README.md)).

## Step 1: circuit breakdown

The input circuit is reduced to a flat list of gates on one or two logical qubits, in circuit order,
with their dependencies. **No circuit optimization in v1:** the circuit runs as written (no Clifford
cancellation, no reordering for cost).

| Input gate | Becomes | Cost |
|---|---|---|
| Pauli (X, Y, Z) | Pauli frame (software) | free |
| CNOT, CZ | kept; transversal gate on two patches | both patches in one visit |
| H | kept; transversal H plus software relabel | one single-qubit layer |
| S | kept; teleported with a Y-state patch | helper patch + one visit |
| Rotation Rz(θ) | synthesised into a sequence of T, H and S | many T gates |
| Toffoli | 7 T + 6 CNOT + 2 H | T gates plus Cliffords |
| T | T gadget (magic state, CNOT, readout, conditional S) | magic state + decoder wait |
| Measurement | transversal readout of every data qubit | in place of a round |
| Initialization | reset data qubits, then one round | one visit |

### Why Cliffords are not propagated

Azure pushes all Cliffords to the end of the circuit. That turns each T into a π/8 rotation about a
**multi-qubit** Pauli. Example: CNOT(1→2) then T on qubit 2 becomes a π/8 rotation about Z₁Z₂
(a phase conditioned on the parity of qubits 1 and 2), then the CNOT. In lattice surgery, measuring a
weight-w Pauli costs about d rounds whatever w is, so this is free for Azure.

Here, a weight-w operation means w patches in the zone at once, and only a few fit. Keeping the
circuit as written means no operation ever needs more than two patches together. The price is that
every Clifford costs time, which is why the counts include CNOT, H and S.

### Rotation synthesis

T gates per rotation is a swappable model:

- Ross–Selinger: `3·log₂(1/ε_syn)`
- Beverland et al.: `0.53·log₂(1/ε_syn) + 5.3`

`ε_syn` is the error allowed per rotation, `ε_syn = P_syn / N_R`, where the synthesis total `P_syn` is
set before lowering and scanned over a few values (decision 48; see [error_model.md](error_model.md)).

## The Pauli frame

Paulis are never applied as gates. Each patch carries two classical bits, `x` and `z`. New
corrections are XORed in, so cancellation is automatic (X then X leaves `x = 0`).

Updates through Cliffords, all classical:

| Gate | Update |
|---|---|
| H | swap `x` and `z` |
| S | `z ^= x` |
| CNOT (c → t) | `x_t ^= x_c`, `z_c ^= z_t` |

The CNOT row is "X rides the arrow, Z climbs back up it".

At a measurement, the frame flips the classical result instead of applying a gate. A Z-basis
measurement is flipped by `x`; a measurement of Z₁Z₂ is flipped by `x₁ ⊕ x₂`. Z bits never affect a
Z measurement.

The frame becomes a physical action only at a T gate: whether the T gadget needs its S correction
depends on decoded results (below).

## CNOT (decision 10)

**One visit holding both patches A and B:**

1. CNOT layer: data qubit i of A with data qubit i of B (or the rotated partner, if one patch has been
   through an H), all `d²` pairs in one layer.
2. The visit's normal QEC round on both patches.

- **Cost:** one extra `t_layer` in a visit both patches needed anyway.
- The CNOT sits between two consecutive rounds of both patches: the previous sweep's round before it,
  the same visit's round after it.
- **Nothing waits for the decoder.** No decision depends on the CNOT's result; the frame is updated
  later.
- **Side costs:** A and B must share a visit, which can add a visit to that sweep if the zone is
  small; and the extra gate lowers the effective threshold, `p_th,eff = p_th / (1 + α_th·x)` for a
  round containing `x` CNOTs.
- **Relies on correlated decoding** (Zhou et al.): the CNOT copies errors between the patches, so the
  decoder reads both patches' syndromes together, before and after the gate. Decoding each patch
  separately would need about d rounds (Sahay et al.).
- `rounds_per_CNOT` is a model parameter, default 1.

### Scheduler rule

Put the CNOT in the first sweep where its dependencies are met, and group A and B in the same visit
of that sweep. Before placing it, check that every earlier gate on A or B is done and that any pending
S correction on A or B that blocks a CNOT has been resolved.

## T gadget (decision 11)

A patch cannot do T directly. It consumes a **magic state** `|T⟩ = (|0⟩ + ω|1⟩)/√2`, with
`ω = e^{iπ/4}`, held in its own patch M.

```
data   ──────●────────────[S]──
             │             ║
|T⟩    ──────⊕──[measure]══╝     (apply S only if the result is 1)
```

Why it works: after the CNOT, measuring M leaves the data with T|ψ⟩ (result 0) or T†|ψ⟩ (result 1).
Since `S·T† = T`, applying S fixes the second case. That happens half the time.

**Timeline on the machine, for data patch D, with `k = 3`:**

```
Sweep n     visit {D, M}: CNOT layer (D → M) → buffer round on D and M → M read out
Sweep n+1   D's usual visit: D's round                     (round 2)
Sweep n+2   D's usual visit: D's round                     (round 3 = k)
            decoder settles M's result                      t_reaction
            result 1 → S on D (Y-state teleport)            half the time
            D's next blocking gate may start
```

- **Buffer round** (`n_buf = 1`, after Turner et al.): M gets one round after the
  CNOT and is read out after it, costing about one extra `t_measure` in that visit.
- **Decode window** (`k = 3`, matching Turner's `n_sep = 3`): the decoder waits for k rounds of D.
  These are D's normal sweep rounds, so they cost waiting, not zone time.
- **Wait before D's next blocking gate:**
  `t_T ≈ t_visit + (k − 1)·t_sweep + t_reaction + (S cost, half the time)`.

### The wait is commutation-aware

D's state is uncertain (T or T†) until the decoder answers. The next gate G on D has to wait only if
G does not commute with S.

| Next gate on D | Waits? |
|---|---|
| T, S, Z, CNOT with D as **control** | no: commutes with S, so S can be applied later |
| H, X, CNOT with D as **target**, X-basis measurement | yes: S must be applied first |

Two pending S corrections on D combine to `S·S = Z`, a Pauli, which goes into the frame.

So `t_T` is charged only where a non-commuting gate follows. Rotation synthesis produces long
`T H T H …` sequences, where every T pays the full wait. This is why reaction time becomes the
bottleneck in rotation-heavy circuits.

**Why M needs no extra rounds after its readout:** reading every data qubit of M in Z gives its Z
stabilizers in software, which serves as its final round. X errors copied from D onto M by the CNOT
show up there; Z errors on M climb back to D and show up in D's later rounds.

**Later option (not v1):** the post-corrected gadget moves the correction to a stored correction
patch so D need not wait for the decoder, at the cost of extra live patches. It is added only if
results show reaction time dominates.

## S gate (decision 12)

S is not transversal on the rotated surface code, so it is **teleported with a Y state**.

- A helper patch Y holds `S|+⟩`.
- One visit holds D and Y: CNOT layer, buffer round on both (`n_buf`, as for T), then Y read out.
- The correction is a Pauli, so it goes into the frame: **no decoder wait and nothing conditional
  afterwards**.

T and S share one gadget mechanism in the scheduler (helper patch, CNOT, readout). They differ in where
the helper comes from (factory vs Y-state preparation) and in T's conditional S.

**Cost:** each Y in preparation or in stock is an extra live patch, taking zone space and lengthening
sweeps. Where Y states come from is described in [factories.md](factories.md).

**Rejected alternatives:**
- In-patch transversal S on the rotated code (Chen et al., arXiv:2412.01391), by temporarily
  reshaping the patch to an unrotated layout. It needs a second mechanism, and its cost has not been
  read.
- Unrotated patches, where fold-transversal S works directly (Moussa; Breuckmann & Burton). They are
  about twice as large: `(2d − 1)²` ions instead of `2d² − 1`.

## H gate (decision 13)

Transversal H (H on every data qubit) swaps X and Z everywhere. The result is still a valid patch,
**rotated by 90°**: X checks sit where Z checks were.

- In lattice surgery the patch would be rotated back, costing about d rounds and extra space.
- Here, the software **records the patch's orientation** instead.
- The next round swaps check roles (ancillas that measured X now measure Z), using the rotated gate
  order so hook errors stay contained.
- Later transversal CNOTs pair qubits by the rotation instead of by position. Example for d = 3, with
  one patch rotated: A1–B3, A2–B6, A3–B9, A4–B2, A5–B5, A6–B8, A7–B1, A8–B4, A9–B7. This is free,
  because every two-qubit layer already moves ions into pairs; a different pairing is just a
  different list for the same step.

**Cost:** one single-qubit layer (`t_1q`) in D's next visit. No extra visit, rounds or decoder wait.

## Measurement (decision 14)

Measuring D reads every data qubit once, in D's next visit, **in place of its round**. The
stabilizers and the logical result are rebuilt in software from those bits.

- **d = 3 example:** read 9 bits `m1…m9`. A Z stabilizer on qubits {1, 2, 4, 5} has value
  `m1 ⊕ m2 ⊕ m4 ⊕ m5`; compare with the last round's value for detection events. The logical Z result
  is the parity along a line across the patch, e.g. `m1 ⊕ m4 ⊕ m7`, after correction.
- Only Z stabilizers can be rebuilt from a Z readout, which is all a Z measurement needs.
- One shot is enough: a wrong reading on one data qubit looks like one data error and is corrected
  by the code distance in space.
- **Z basis:** readout only (`t_measure`, in parallel with the other patches' ancilla readout).
  **X basis:** one `t_1q` layer first. D's H orientation decides which applies.
- **Decoder wait:** final measurements are decoded afterwards, with no wait. A mid-circuit
  measurement that controls later gates makes them wait `t_reaction`.
- A measured patch is no longer live and **leaves the sweep**, so sweeps get shorter. The live-patch
  count changes during the run.

Contrast with Azure: after Cliffords are pushed to the end, each final measurement is a multi-qubit
Pauli measurement done by lattice surgery, costing one logical cycle (d rounds).

## Initialization (decision 14)

A new logical qubit (`|0⟩` or `|+⟩`): reset its data qubits (`t_reset`), then one round in its first
visit. After that it joins the sweeps as a live patch.

## Summary of costs

| Operation | Zone time | Waiting | Extra live patches |
|---|---|---|---|
| Pauli | none | none | none |
| CNOT | +1 `t_layer`, shared visit | none | none |
| H | +1 `t_1q` | none | none |
| S | shared visit with Y, +1 `t_layer`, ~+1 `t_measure` | none | Y patch |
| T | shared visit with M, +1 `t_layer`, ~+1 `t_measure` | `(k−1)·t_sweep + t_reaction` before a blocking gate | M patch (and Y half the time) |
| Measurement | readout in place of a round (+ `t_1q` for X basis) | `t_reaction` only if a later gate depends on it | removes a patch |
| Initialization | `t_reset` + one round | none | adds a patch |
