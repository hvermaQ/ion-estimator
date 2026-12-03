# Error model

How the probability that the run fails is calculated (design decisions 15, 35–37, 48, 50; v1.3).

## Total failure probability

The run fails if any one of four things goes wrong. Each is small and they are independent, so they
**add**:

```
P_fail ≈ P_mem + P_T + P_Y + P_syn
```

| Term | Question it answers | How |
|---|---|---|
| `P_mem` | Did the data survive? | sum of `p_L` over every round of every **data** patch |
| `P_T` | Was each magic state good when it acted? | sum of the running errors of the magic states consumed |
| `P_Y` | Was each Y state good when it acted? | sum of the running errors of the Y states consumed |
| `P_syn` | How close is the rotation synthesis? | `N_R · ε_syn`, the synthesis total |

`N_R` is the number of rotations and `ε_syn` the error allowed per rotation.

## Two kinds of error

- **Faults inside a patch** become logical errors through the power law: `p_L` per patch per round.
- **A state that is logically wrong** (a bad magic or Y state) passes its error 1:1 to the data patch
  that consumes it.

A helper state carries the second kind, and collects the first kind while it is made and while it
waits. That is why each state has a **running error** (below).

## Logical error per round

```
p_L      = A · (p_eff / p_th,eff)^((d+1)/2)        capped at 1/2
p_eff    = p_2q + idle / T2
p_th,eff = p_th / (1 + α_th · x)
```

- **`idle` is per patch** (decision 35): the time from the end of that patch's previous round to the
  start of its current visit. Its own visit is not counted. The idle term is used also when the visit
  carries a gate: a round must correct everything since the previous round, and only a round resets the
  clock.
- **v1 uses `p_2q` for all operations.** Two-qubit gates dominate, so this is slightly pessimistic.
  `p_1q` waits for v1.5's fitted noise model.
- **`p_th,eff`**: a round that follows `x` transversal CNOTs is noisier, which lowers the effective
  threshold. `α_th ≈ 1/6` (Zhou et al., fitted to their atom noise model, not to ions). At `x = 1` a
  1% threshold becomes about 0.86%. This applies to every transversal CNOT, between data patches, in a
  gadget, or between the patches of a factory.

**Example: 5 patches, a zone of 4.** Each sweep has two visits, V1 (A, B, C, D) and V2 (E).

| Patch | Waits during | Idle time |
|---|---|---|
| A, B, C, D | V2 | the duration of V2 |
| E | V1 | the duration of V1 |

No patch is charged the whole sweep, V1 + V2.

**Back to back.** If every live patch fits one visit and stays in the zone (zone residency), each
round starts when the last one ended: `idle = 0`, `p_eff = p_2q`, and `P_mem` has no idle part.

## The running error of a helper state

```
e(state) = what its factory left
         + p_L of every round it waits (in stock, or held finished in its factory)
         + p_L of its consumption round (the CNOT round with the data patch)
```

Each round uses the state's own idle time. When a gadget consumes the state, `e(state)` is added to
`P_T` (or `P_Y`). The stock is a queue: the oldest state is consumed first. A state never consumed, and
a factory that never works, add nothing. What a factory leaves is described in
[factories.md](factories.md). A state's error is capped at 1.

## Why logical error can rise with d

A larger d makes `p_L` smaller at fixed `p_eff`. But bigger patches fit fewer per visit, so patches
wait longer, `p_eff` rises, and the exponent `(d+1)/2` then amplifies a worse ratio. Depending on the
machine, error can fall with d, rise with d, or have no valid d at all. The solver scans d directly for
this reason, and a test case keeps an example where error rises with d.

## One budget

A point is accepted if

```
P_mem + P_T + P_Y ≤ ε − P_syn
```

A bad helper state is one more route to a logical error on the data, counted once, so it needs no
share of its own (decision 37). Error shares are still reported, as composition, not as limits.

**The synthesis total is scanned** (decision 48). `P_syn` fixes the T gates per rotation
(`≈ 3·log2(N_R / P_syn)` with Ross–Selinger), so it is set before lowering. For circuits with
rotations it takes a few values (`scan.synthesis_share`, default a tenth, a third and half of ε); each
is lowered and scheduled, and the scheduled errors get `ε − P_syn`. Halving `P_syn` adds only about 3 T
gates per rotation, so a few values find the flat optimum. Circuits without rotations have
`P_syn = 0`.

## Reported with each point

- **Error shares**, e.g. "P_mem 44%, P_T 39%, P_Y 17%".
- **`P_mem` split into idle and active** (decision 25): active is what the rounds would cost with no
  waiting, idle the rest.
- **`mean_p_eff`**: the average `p_eff` over the data patches' rounds.

## Contrast with Azure

Azure computes memory error as logical qubits × logical cycles × one fixed `p_L`. Here the error comes
from the rounds the schedule actually ran, each at its own `p_eff`. A slower schedule therefore raises
the error twice: more rounds, and a worse `p_L` per round.

## Before v1.3

v1.1 and v1.2 charged every patch the whole sweep as idle time, counted stock patches in `P_mem`, used
`N_T · p_out` at the run's average `p_eff` for the helper terms, and split ε in equal thirds (synthesis,
helper states, memory) with a rejection per share. Stored batches up to `circuits_v3` and
`tiled_20261112` use those rules.
