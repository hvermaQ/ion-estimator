# Scheduler

The scheduler turns a logical circuit into a timed sequence of sweeps and visits on the machine. The
run time, the error and the bottlenecks are all read off its output.

This page describes v1.3; what changed against v1.1 and v1.2 is listed at the end.

## Input

- **The gate DAG**: every logical operation from the circuit breakdown
  ([logical_operations.md](logical_operations.md)), with its dependencies.
- **The live-patch set**: data patches, plus helper patches in preparation or in stock.
- **Supply units**: `F_T` magic-state units and `F_Y` Y-state units, each working through the phases of
  its design when a state is ordered ([factories.md](factories.md)), up to the stock limit.
- **Timing and decoder models** from the hardware config.

The DAG is kept generic: a list of **groups of qubits that must meet**, with dependencies. It must not
assume patches or pairs. That way any joint operation is just another group, under
the same zone and junction limits.

## Rules every schedule obeys

1. **Every live patch gets one QEC round per sweep** (v1 rule).
2. **A visit holds at most `S` ions**, and patches are never split.
3. **A two-patch operation** (CNOT, or a gadget with its helper) puts both patches in the same visit.
   The operation's layer goes at the start of the visit, and the visit's round follows it.
4. **Dependencies:** a gate starts only after every earlier gate on its patches is done.
5. **Helpers:** a T or S gadget starts only when a magic or Y state is in stock; it takes the oldest.
6. **Pending S corrections** after a T gadget block only gates that do not commute with S (H, X, CNOT
   with the patch as target, X-basis measurement), and only until `k` rounds plus `t_reaction` have
   passed and the S has been applied.
7. **Measurements remove a patch** from later sweeps; initializations add one.
8. **Zone residency** (decision 34, `zone_residency: true`): a patch that is also in its zone's next
   visit stays in the zone, so it is neither unloaded nor reloaded; a visit that loads nothing new skips
   the post-transport cooling (`t_cool`). In the flat model transport is one lump per visit, paid
   unless the visit holds exactly the previous visit's patches; on the tiled chip only the patches that
   leave or arrive move. It matters when a zone's patches fit one visit (every round used to unload and
   reload them); when patches take turns, nothing stays. `zone_residency: false` is the v1.1 behaviour.
   This is the one-visit-ahead case of windowed scheduling: a longer window could also order and pack
   visits so that patches with consecutive operations land in adjacent visits (for example, reversing
   the visit order every other sweep keeps the boundary visit's patches in place).

**v1 simplification (proposed):** at most one logical operation per patch per visit, since every
operation is followed by that visit's round. Combining a single-qubit layer (an H) with another
operation in the same visit is a later optimisation.

## Policy: greedy list scheduling with critical-path priority (decision 22)

Each sweep:

1. **Find ready operations**: dependencies met, helpers in stock, no blocking S pending.
2. **Order them by priority**: the longest remaining path to the end of the circuit first.
3. **Pack visits**: place ready operations in priority order, each with its partner patch, into visits
   that still have room. Operations that do not fit wait for the next sweep.
4. **Fill the remaining live patches** into visits (fullest first), so every live patch gets its round.
5. **Advance time** by the sum of the visit times, charge each patch its round at its own `p_eff`,
   give every working supply unit its round, place new orders, and record everything.

"Fill the zone" stays the best grouping even if in-zone parallelism is limited later: the gate work per
sweep is the same, and fuller visits mean fewer trips.

Quanti found that exact reordering (CP-SAT) gains little on structured arithmetic, whose T gates sit on
the critical path, so a good greedy policy is enough for v1. The policy is a model-config choice, so
others can be added.

## Expected values and random draws

Two things are random: whether a T gadget needs its S (half the time), and how many attempts a
factory takes. Each can be modelled by its expected value or drawn (model config):

| Setting | Expected (default) | Random |
|---|---|---|
| `s_correction_policy` | `alternate`: the 1st, 3rd, 5th … T gadget needs its S (`always`: every one) | `random`: each T gadget draws it with p = 1/2 |
| `factory_output` | `expected`: every checked attempt lasts its mean time | `random`: each attempt drawn pass/fail ([factories.md](factories.md)) |

With anything random, each point is scheduled once per seed (`sampling.seeds`, default 20, from
`sampling.base_seed`); every point uses the same seeds. Reported: runtime and error terms as means over
seeds (the failure probability is an expectation over the draws), peak qubits as the maximum, and the
runtime spread (min, median, p90, max, standard deviation). The trace and profiles are those of the
median run. `configs/model/random.yaml` is the default model with both drawn.

**Lower bound with drawn output.** `ceil(N_T / F_T) · expected rounds` is not a bound for one run: a
lucky run beats it. With drawn output the supply term uses the run's own draws: the factory rounds by
which its `N_T`-th state was complete (pauses excluded), times the shortest visit.

**What the draws change** (2026-11-11, 9 circuits on Apollo and the optimistic file, 20 seeds, at the
expected-mode frontier points): the mean runtime stays within 7% of the expected-value runtime. The
spread is wide for few T gates (Toffoli, 7 T: 0.86–1.40× the mean) and narrow for many (QFT on 4
qubits, 324 T: 0.98–1.03×). With a low-acceptance factory (gsj, check distance 3, p = 1/4) the Toffoli
spread is 0.61–1.58×, and its mean is 10% below the expected value with two factories: each state goes to
whichever factory finishes first, and the earliest of two random finishes is earlier than the mean.

## What the scheduler records

- **Schedule trace** (decision 24): every visit, with its patches, layers, start and end times.
- **Time profiles**, each with average and peak: live patches, zone occupancy, magic and Y consumption.
- **Errors**: `P_mem` from the data patches' rounds, `P_T` and `P_Y` from the states consumed (see
  [error_model.md](error_model.md)).
- **Delay causes** for every operation: time spent waiting for a visit slot, for a helper, or for the
  decoder.

Only a traced run keeps every sweep and visit. Otherwise sweeps that repeat an idle sweep (waiting for
a factory or the decoder, zone unchanged, nothing happening in any factory) are added up without being
rebuilt; the results agree to rounding (`docs/implementation_notes.md`, "Skipping idle sweeps").

## Bottleneck shares

Trace back from the last operation along the chain of operations that determined its start time, and
assign each delay on that chain to a cause:

| Cause | Meaning |
|---|---|
| **zone** | waiting for a slot in a visit, because the sweep is long or the zone is full |
| **factory** | waiting for a magic or Y state |
| **reaction** | waiting for the decoder (T gadget corrections, measurement-controlled gates) |

Reported as shares, e.g. "60% reaction, 30% zone, 10% factory".

## Lower bound (decision 23)

Each point reports, next to its scheduled runtime:

```
lower bound = max( critical path,
                   T count ÷ supply rate,
                   reaction depth × t_reaction )
```

- **critical path**: the longest chain of dependent operations, each at its minimum duration;
- **supply rate**: magic states per second from `F_T` units, each at its design's rounds per output;
- **reaction depth**: the longest chain of operations that each wait for the decoder.

The scheduled runtime can never be below the bound. A large gap shows how much scheduling itself
costs, and a scheduled runtime below the bound is a bug.

## Multiple zones (v1.2, `tiled.py`)

With `layout_model.route_model: routed` the solver runs `tiled.schedule_tiled` on the tiled chip
(design decisions 27–33, 50; geometry in [architecture.md](architecture.md#the-chip-segments-junctions-zones)).
Every decision about operations is the v1.1 one (readiness, priority, one operation per patch per
sweep, S corrections, decoder windows, production, random draws, error accounting). What changes:

- **Tiles.** `G` tiles, each a zone of `S` ions (`z × z` slots, `z = ⌈√(patches per visit)⌉`) with
  rings of shelf slots; `G = max` uses enough data tiles that each holds one visit's worth of data
  patches beside its permanent helpers.
- **Placement** (`placement.py`). Patches are placed greedily, growing along the CNOT graph, each
  into the tile with most of its partners; a tile fills up to `max(⌈patches / tiles⌉, one visit)`.
  Tiles left without data patches stay idle (no factories). Helpers take the slots nearest the zone,
  then data patches in placement order.
- **Helpers.** `per_tile`: each data tile has `F_T` factories with their stock and `F_Y` Y-preparation
  units with theirs. `factory_tiles`: the central tiles hold `F_T` factories each; finished states are
  delivered to the data tile furthest short of its forecast demand and can be used from the next sweep.
  Factory and Y-preparation patches keep reserved slots next to the zone; a stored state takes a free
  slot and returns it when used. Since v1.4 (decision 57) the solver scans the placement per point,
  `per_tile` being *distributed* and `factory_tiles` *centralized* on `n_F` tiles, and passes the chip's
  total number of factories (`F_T_total`): it is spread evenly over the tiles that hold factories (one
  more on some when it does not divide), a distributed point needs at least one per data tile, and the
  tile sizes are settled by repeating placement until the spread is stable. `F_Y` stays per data tile.
  Both schedulers also record live ions over time (`QubitProfile`): the average and the profile.
- **CNOT between tiles.** One patch travels to the other tile's zone and is packed into that tile's
  visit; afterwards it stays there, or returns if the tile would exceed `⌈mean⌉ + 1` patches.
- **A sweep in lockstep.** Each tile packs its own live patches into visits (as v1.1, capacity `S`).
  A sweep has as many cycles as the busiest tile has visits. Each cycle: an **unload** phase (every
  zone empties its last visit), a **load** phase (every zone fills its next visit; trips between
  tiles and deliveries happen here), and a **gate period** (cool, layers, readout) as long as the
  slowest tile's. A move phase lasts as long as the longest route or the busiest junction group
  (a zone's `4z` entries, or the `T` crossings on a tile border), crystals passing one at a time
  (`layout.phase_time`). The run ends with a final unload, as every v1.1 visit includes one.
- **Outputs.** `transport_share` (time in move phases / runtime), `n_cross_tile`, and `layout` (tiles
  used: data, factory, idle; zone and tile size; crystals per patch; peak entry load) per point.
- **Known shortcut: a new state's first unload** (found 2026-11-18, not yet fixed). A finished state
  is its factory's patch renamed: it leaves the zone at that visit's unload and takes the nearest free
  shelf slot (`take`, free slots sorted by `m`). The rename keeps the factory patch's unload trip
  (`resident[t][new] = resident[t].pop(old)`), so that first unload is charged at the factory's reserved
  slot distance (`m = 1`), not at the slot the state takes. When the nearest free slot is a corner
  (`m = 2`) the trip is understated by one slot, `d·t_hop + t_cross` (0.13 ms at generation 3, d = 3),
  once per state; every later visit uses the state's own slot (`state_item`). A factory has no fixed
  output port: "near the zone" means the nearest free slot, reached by an ordinary unload.
- **Known shortcut: junctions passed straight through** (found 2026-11-18, not yet fixed). A route
  counts `m + 1` junctions (`layout.route_time`: leave the storage row, cross `m − 1` corridors, enter
  the zone). A junction where another storage row joins the corridor, passed without turning, is not
  counted, though an ion must still go through it. The trip drawn in
  `figures/architecture/chip_one_zone.png` touches 4 junctions (leave D1's top row, pass D1's bottom
  row, cross the corridor, enter the zone) and is counted as 3. So routes are short by about one
  `t_cross` per storage row passed on the corridor (70.7 µs at generation 3), and the busiest-junction
  queues miss the traffic through those junctions.

`route_model: flat` keeps the v1.1 scheduler (one zone, `d·√N` trips) and refuses `G > 1`.

## What v1.3 changed (decisions 35–50)

- **Per-patch idle clock.** Each live patch remembers when its last round ended; a round's `p_eff`
  uses the time from then to the start of the patch's current visit.
- **States as a queue with running errors.** A state adds each round's `p_L` to its own error while it
  waits; a gadget takes the oldest state, and that state's error is booked into `P_T` or `P_Y`.
- **Factories as phases.** Each sweep a working unit's current phase puts its patches in the zone's
  visits, gets a round and adds its `p_L` to the state in progress; phases that open with CNOTs, and the
  consume step, put their patches in visits two by two for that round.
- **Just-in-time production**, with the forecast from each patch's next operations.
- **Stock limit** `max_stock` in both models; on the tiled chip a stored state takes and returns a slot.
- **Skipping idle sweeps** now also stops at the next event in any factory (the end of a phase, a CNOT
  round); in a skipped sweep every patch has waited the rest of the sweep.

## Tuned round interval (decisions 70–71, `intervals.py`)

`round_interval: every_sweep` (the default) keeps every rule above. With `tuned` an idle patch may go
without a round for some sweeps; the model file `configs/model/roadmap_tuned.yaml` is `roadmap.yaml` with
this one change.

- **Who may skip.** Idle data patches (`round_interval_patches: data`), or also stored T and Y states
  (`data_and_stock`). Never: factory and Y-preparation patches, a data patch in a decoder window or with a
  correction open, one whose next operation is ready and waits only for zone room, one about to move to
  another tile. A patch whose next operation waits for a magic or Y state, or for another patch's chain,
  is idle.
- **When it gets its next round (clock rule).** At the start of a sweep an idle patch skips while
  `g < τ*`, `g` the time since its last round ended. The gap overshoots `τ*` by at most one sweep.
- **Refresh.** With `round_interval_refresh: true` (default) a gate whose patch skipped the last sweep
  waits one sweep (bottleneck cause `refresh`) while the patch gets a round. The check comes after the
  helper-state check, so a patch waiting for a state keeps skipping until the state is there. A stored
  state has no refresh: its gap is charged on the round in which it is consumed.
- **Charge.** Skipped sweeps cost nothing; the next round pays for the whole gap `g`:
  - assumed values: `p_L(p_2q + g/T2)`, as every round already is; `τ* = (T2·p_2q − k·t)/(k − 1)`,
    `k = (d+1)/2`, `t = gate_time()` (none, so every sweep, when not positive);
  - simulated values (`--fits`): `p_L(p_2q) · ratio(g)` from `configs/fits/interval_<hardware>.yaml`
    (written by `sims/write_interval_table.py`): linear between simulated waits, never below 1, the last
    ratio past the longest wait (counted). The table must hold every scanned `d`, or the run refuses.
  Patches that never skip keep `p_eff` as before; in `data_and_stock` mode stored states are charged
  like data patches.
- **Sweeps.** Skipping patches leave the visits (shorter sweeps, active gates sooner); they still count as
  live patches for trip lengths and qubits. A sweep in which every patch skips and nothing else is live
  has no visits and lasts until the first patch is due. Repeated idle sweeps are fast-forwarded only
  while the same patches get rounds, and the jump stops where a skipping patch becomes due.
- **Reported** (`interval` in each point, and `rounds_skipped`, `visits_saved` in `points.csv`): rounds
  skipped, visits saved per sweep against packing every patch, lockstep cycles saved per tile and in all,
  gates delayed by a refresh, rounds charged past the table. Every tiled run also reports
  `tile_wait_cycles`, the cycles each tile waits for the busiest. Runtime saved and the change in `P_mem`
  come from a tuned batch against its every-sweep twin: `scripts/compare_runs.py` compares the frontiers
  and the same machine (circuit, hardware, d, tiles, placement, factories, design, `P_syn`) accepted in
  both runs.
