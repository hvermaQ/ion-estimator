# Decoder

The decoder turns raw syndrome measurements into corrections and logical results. In this estimator it
matters in two places:

1. **Reaction time** on the feed-forward path: measure → decode → correct. The T gadget's conditional
   S, and any gate controlled by a mid-circuit measurement, waits for it.
2. **Throughput**: if decoding falls behind the rate at which rounds arrive, the backlog grows without
   bound (Terhal). That is a hard constraint, not a slowdown.

Decoding is a constraint check here, not a central model, but its timing is a formula rather than a
constant (decision 18).

## How errors are found

Every round, each ancilla measures its stabilizer and gets ±1. What matters is **change between
rounds**: a stabilizer that flips is a detection event.

- A data-qubit error flips the stabilizers next to it: events side by side, in the same round.
- A measurement error makes one stabilizer read wrong for one round: events at the same place, one
  round apart.

The decoder pairs up events in space and time in the most likely way and decides which errors
happened. The corrections go into the Pauli frame (see [logical_operations.md](logical_operations.md));
no gates are applied.

## Correlated decoding

A transversal CNOT copies errors between patches (X from control to target, Z from target to control).
So after the gate, one patch's syndrome can show an error that started in the other. The decoder must
read both patches **together**, before and after the gate. This is what lets a transversal CNOT get by
with one round (Zhou et al.). Decoding each patch separately would need about d rounds
(Sahay et al., arXiv:2408.01393).

In the simulations (v1.9, design decision 74): ordered matching approximates this joint decoding and keeps
the distance; BP-OSD decodes the whole joint error model, slowly, and v1.9 compares the two at d = 3, 5.
PyMatching's correlated matching does not apply across a CNOT (one fault fires three checks, which do not
split into pairs; [simulation_plan.md](simulation_plan.md#decoders)); it is used for the Y state, one patch.
A linked run chooses with `--fit-decoder correlated`: correlated matching for the Y state, ordered across
CNOTs, plain matching for memory.

## Reaction time

```
t_reaction = t_comm + t_compute + window · t_decode(N)
t_decode(N) = α_dec · N^β_dec            per round of syndrome data
```

| Symbol | Meaning |
|---|---|
| `N` | Nodes in the decoding graph. A distance-d patch has about `d²`; correlated decoding covers all patches decoded together (2–3 patches for a gadget). |
| `window` | Rounds decoded together. For the T gadget this is `k` (default 3). |
| `α_dec`, `β_dec` | Fitted per decoder algorithm and platform (Khalid et al.). |
| `t_comm` | Round trip between the machine and the decoder (assumed; 10 µs in the hardware files). |
| `t_compute` | Classical processing after decoding. |

`α_dec`, `β_dec`, `t_comm` and `t_compute` come from the hardware config. Published fits cover
several decoders and platforms (collision clustering on FPGA and ASIC, for example); which one applies is a config choice.

Because the window covers `k` rounds and N grows with `d²`, reaction time grows with d. A constant
reaction time would hide that.

## Throughput check

Decoding one round of a patch must take no longer than the time between that patch's rounds:

```
t_decode(N) ≤ t_sweep
```

A point that fails is rejected. With ion cycle times this rarely binds, but it is checked rather than
assumed.

## Where reaction time shows up in the results

- In `t_T`, the wait before a blocking gate after a T gadget.
- As the **reaction** share in each point's bottleneck shares.
- In the lower bound `reaction depth × t_reaction` (see [scheduler.md](scheduler.md)).

## What is assumed, and deferred to simulation (design decision 65)

With ion round times the decode time is negligible: reaction time is about 15 µs (set by `t_comm` and
`t_compute`) against rounds of 0.36 to 2.9 ms, and the throughput check never binds. The decoder
value our runtimes are sensitive to is the window `k` (default 3, from Turner et al.): every
T gate waits that many rounds. Four things are assumptions until the v1.5 simulations answer them:
`A`, `p_th` and `α_th` are not tied to a named decoder; joint decoding is taken to cover two patches,
though errors spread across every patch a chain of transversal CNOTs connects; `k` is borrowed; and
the time fit was measured for single-patch memory, not for joint decoding of gates.

## Note on naming

The design log uses `α` both for the threshold penalty and for the decoder prefactor. These docs use
`α_th` for the first and `α_dec`, `β_dec` for the second.
