# Architecture

## The core idea

Superconducting machines pay for connectivity with **space**: qubits sit still on a grid, so to make
two logical qubits interact, extra patches are reserved as routing space (lattice surgery).

Ions pay for it with **time**: qubits can be moved, so two logical qubits interact by being carried
into the same gate zone. Most of the differences between this estimator and closed-form estimators
follow from that.

## Building blocks

| Term | Meaning |
|---|---|
| **Patch** | One logical qubit in the rotated surface code of distance `d`: `d²` data qubits plus `d² − 1` ancilla qubits, so `2d² − 1` ions. A patch is never split across zones. |
| **Zone** | The region where gates and measurements happen. It holds up to `S` ions, so a whole patch (or several) fits inside. `S` is a hardware parameter. |
| **Shelf** | The storage region a zone serves. Patches wait there between visits and pick up idle error. |
| **Visit** | One trip: load patches into the zone, run their gate layers, measure, reset, unload. A unit of **time**. |
| **Sweep** | Enough visits for every live patch to get one QEC round. The machine-wide cycle. |
| **Live patch** | Any patch that holds quantum information and therefore needs QEC rounds: data patches, helper states in stock, and the patches of the phase a factory is running. |

Zone capacity is a unit of **space**; a visit is a unit of **time**. They are separate quantities.

### How many patches fit in a zone

| | d = 3 (17 ions) | d = 5 (49) | d = 7 (97) |
|---|---|---|---|
| 50-ion zone | 2 | 1 | 0 |
| 100-ion zone | 5 | 2 | 1 |

A transversal CNOT needs both patches in the zone at once, so `S` caps `d`: d = 3 at 50 ions, d = 5
at 100. The same applies to a factory's output patch and to any intermediate patch a factory needs in
the zone. The values 50–100 are illustrative; `S` comes from the hardware config.

## The chip: segments, junctions, zones

Ions float just above the chip surface, held by electric fields from electrodes on it.

- **Segment:** a straight stretch of trap where a few ions sit in a row (a crystal). Ions move along a
  segment when the electrode voltages change (shuttling). Within a segment ions cannot pass each other,
  so their order is fixed.
- **Junction:** where segments meet, usually a cross with four arms, sometimes a T with three. It is the
  only place an ion can turn onto another segment, so junctions make the chip a 2D grid rather than a
  line. A junction passes one ion, or one small crystal, at a time, so moves that need the same
  junction queue. Crossing one heats the ions, which is part of why a visit includes cooling.
- **Zone and shelf:** a zone is a group of segments with the lasers (or electronic control) for gates
  and readout; a shelf is segments used only for storage.

So the lattice is made of traps and junctions, not of ions:

```
   ┼───┼───┼      ┼ = junction
   │   │   │      ─ and │ = segments, each holding a short row of ions
   ┼───┼───┼
```

**Example: moving one ion to the neighbouring segment** (today's measured times, generation 0 in v1.4; the Apollo file used the same): split it off its row
(`t_split`, 128 µs), shift to the junction (`t_hop`, 58 µs), enter and leave the junction
(`t_junction_in` + `t_junction_out`, 100 + 100 µs), shift on (58 µs), merge into the new row
(`t_merge`, 128 µs): 572 µs in total.

**What v1.1 assumes.** One gate zone at the centre of the grid; every live patch (data, factories,
magic and Y states) waits on the shelves around it and takes turns in the zone:

![The chip as v1.1 models it](../figures/architecture/chip_one_zone.png)

Junctions sit only on the corridors: where two corridors cross, and where a storage or zone row joins
a corridor. There is none inside a patch's storage rows, because shelves only store (no QEC happens
there), and none inside the zone, because re-pairing between CNOT layers is a shift along the row
(`t_reposition` = split + shift + merge + re-cool, 614 µs with today's measured times).

A visit's trip is about `d·√N` segment hops (`N` live patches; the worst case for a layout of `N`
patches with the zone at its centre) plus `junctions_per_trip` junction crossings (1 in the roadmap
files), each way ([hardware.md](hardware.md), `t_load`). The trip drawn crosses 3 junctions, so the
single crossing is an undercount for a grid like this; the model also does not track which corridor a
patch takes or whether two trips meet at a junction. Both are v1.2. The figure is drawn by
`scripts/draw_chip.py`.

## Why sweeps exist

Every live patch needs QEC rounds regularly, even when it is doing nothing; otherwise errors pile up.
The zone holds only a few patches at a time. So the machine cycles through all live patches.

**Example.** 6 patches (A–F), d = 3, `S` = 50, so 2 patches fit per visit:

```
Sweep 1:  visit {A,B} → visit {C,D} → visit {E,F}
Sweep 2:  visit {A,B} → visit {C,D} → visit {E,F}
...
```

- One sweep is 3 visits. Each patch spends 1 visit in the zone and waits 2 on the shelf.
- `t_sweep` is the sum of the visit times. It plays the role of Azure's fixed round time, except that
  it **grows with the number of live patches**.
- `t_sweep` is also the time a patch waits between rounds, which sets its idle error
  (see [error_model.md](error_model.md)). Since v1.3 (decision 35) the idle time is per patch, from
  the end of its last round to the start of its current visit: in the example each patch is charged
  its 2 visits on the shelf, not the whole 3-visit sweep.

Logical gates ride inside sweeps. For a CNOT between A and C, that sweep is regrouped as
`{A,C}, {B,D}, {E,F}`, and the CNOT adds one gate layer to the `{A,C}` visit.

**v1 rule:** every live patch gets one QEC round per sweep. It stays the default; refreshing idle
patches less often is the v1.6 option `round_interval: tuned` ([scheduler.md](scheduler.md), [roadmap.md](roadmap.md)).

## The feedback loop

More live patches (more data, more factories, more stock) → more visits per sweep → longer
`t_sweep` → more idle error per round → worse logical error. So:

- adding a factory can make the run **slower**, because its patches lengthen every sweep;
- logical error can **rise** with d, because bigger patches fit fewer per visit;
- for some machines no valid d exists at all.

Azure has no such loop: its round time is fixed. Capturing this loop is the reason the estimator
schedules instead of using formulas.

## Timing hierarchy

Three times nest inside each other:

| Symbol | Meaning | Formula |
|---|---|---|
| `t_load` | Shuttling only: moving patches into the zone and back out | `t_load(d, N)`, see [hardware.md](hardware.md) |
| `t_visit` | One whole visit | `t_load + t_cool + layer time + t_measure + t_reset` |
| `t_sweep` | Every live patch gets one round | sum of the visit times in the sweep |

The layer time inside a visit is:

- a plain QEC round: `2·t_1q + 4·t_layer` (four two-qubit layers plus a basis-change layer on the
  X-check ancillas before and after);
- each transversal CNOT adds one `t_layer`; H and an X-basis readout add one `t_1q`;
- `t_layer = t_2q + t_reposition`.

`t_load`, `t_cool`, `t_measure` and `t_reset` are paid **once per visit**, whatever the visit
contains. Gates only add layers. The scheduler's main job is therefore to fit gates into visits that
are happening anyway.

**Example**, one sweep holding a CNOT(A, C), 6 patches, 2 per visit:

```
visit {A,C}:  t_load + t_cool + 2·t_1q + 5·t_layer + t_measure + t_reset   ← CNOT + round
visit {B,D}:  t_load + t_cool + 2·t_1q + 4·t_layer + t_measure + t_reset   ← round
visit {E,F}:  t_load + t_cool + 2·t_1q + 4·t_layer + t_measure + t_reset   ← round
────────────
t_sweep = sum of the three
```

## Inside a visit

- Gates follow the dependency DAG of the circuit and of the QEC round.
- All loaded ions are assumed able to gate together, so a layer is limited only by the DAG and by
  zone capacity (at most `S/2` pairs). A round's gate count grows as `4d(d−1)`, but its depth stays 4.
- The gate order within each stabilizer check is fixed to contain hook errors.
- Between layers, partners change (each ancilla meets a different data qubit), so ions are moved into
  the new pairs. All pairs move at once: one `t_reposition` per layer. On hardware where any two ions
  can gate without moving, `t_reposition = 0`.
- **Zone residency** (decision 34): a patch that is also in the zone's next visit stays there; only
  patches that leave or arrive are moved, and a visit loading nothing new skips the post-transport
  cooling. When all live patches fit one visit, they stay in the zone round after round.
- **Limited parallelism is deferred.** If the zone can run only some gates at once, that will only
  change the time per layer, `t_layer(n_pairs)`. The sweep and visit structure does not change, and
  "fill the zone" stays the best grouping.

## One zone (v1.1) and many zones (v1.2)

- **v1.1:** one zone, one shelf. Everything above.
- **v1.2:** several zones, each with its own shelf, running in lockstep. Zone positions are part of the
  chip design, so the hardware file fixes them with a template (decided, design decision 27): the chip
  is tiled into `G` identical tiles, each one zone with rings of shelf slots around it.

  ![v1.2: the chip tiled into G tiles](../figures/architecture/chip_tiles_proposal.png)

  Distances count in slots, a slot being about `d` segments wide: a trip from ring `r` to its own zone
  is about `r·d` hops and `r + 1` junctions. Built in `layout.py` (the geometry as built:
  `figures/architecture/chip_from_layout_G4.png`) and scheduled by `tiled.py`; see
  [scheduler.md](scheduler.md#multiple-zones-v12-tiledpy). A trip inside a tile is about `d·√(N/G)` hops, and
  tiles run their visits in parallel, so a sweep lasts as long as the busiest tile. A CNOT between
  patches in different tiles sends one patch to the other's zone. The estimator's job is placing
  patches: which tile each patch lives in, keeping CNOT partners (and factories with the patches they
  feed) together where it can. A machine-wide cycle is a gate phase followed by a move phase. Patches crossing between shelves pass through junctions, and a
  junction carries one ion at a time, so moves queue; the move phase is set by the busiest junction.
  QEC rounds repeat, so one round on one repeating unit is planned once and reused.

## Limits the model must reduce to

These are tests as well as sanity checks:

- As `T2 → ∞`, the idle penalty vanishes and `p_eff → p_2q`.
- With one zone per patch, a sweep is a single visit and `t_sweep = t_visit` (roughly the
  Jones & Murali picture, where every trap can gate).

## Literature precedent

- Blocks moved into an entangling zone for a transversal CNOT, with idle blocks in storage:
  Bluvstein et al. (neutral atoms).
- Scheduling logical transversal gates on zoned hardware: Stade et al. (neutral atoms).
- Transversal CNOTs with shuttling in segmented ion traps: Gutiérrez, Müller & Bermudez
  (arXiv:1801.07035).
- The sweep itself (cycling all live patches through a gate zone, with `t_sweep` setting idle error)
  was not found in the literature; it is this estimator's own model.
- Jones & Murali (arXiv:2510.23519) spread each patch over many 2-ion traps rather than one large
  zone. Their round times are a useful anchor but follow a different layout.
