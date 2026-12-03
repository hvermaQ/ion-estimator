# Implementation notes (v1.1 code)

Choices the code makes that the design documents leave open, and simplifications to revisit. Each is
a candidate for a design decision.

## Circuit input

- Circuits come from Qiskit (`QuantumCircuit`, or OpenQASM 2/3 files read through Qiskit), QIR text
  (`.ll`, base profile: straight-line calls, static qubits), JSON gate lists, or built-ins. tket is
  not used.
- Gates outside the supported set are rewritten by `qiskit.transpile` at optimization level 0:
  decomposition only, no optimization, consistent with "the circuit runs as written".
- Classically controlled gates (mid-circuit feed-forward) are not read from any input format yet, so
  the `t_reaction` wait for measurement-controlled gates is never triggered in v1.1 runs.

## Lowering

- **SWAP is a free relabel** of which patch holds which logical qubit; patches are physically movable,
  so only bookkeeping changes.
- **Rotations** become a proxy sequence `T H T H … T` with the synthesis model's T count. Right T count
  and alternating structure, meaningless unitary.
- T† is costed as T, S† as S. `ry(θ)` = S†·H·Rz(θ)·H·S; `rx(θ)` = H·Rz(θ)·H.
- **Initialization** runs as soon as it is ready, so every qubit is live from the first sweep (no lazy
  allocation). Conservative: more live patches than strictly needed early in the run.

## Scheduler

- **At most one logical operation per patch per sweep**, since each is followed by that visit's round.
- **Expected S corrections:** with `s_correction_policy: alternate`, the 1st, 3rd, 5th … T gadget
  needs its S (rounding the expected half up); `always` charges every one; `random` draws each with
  p = 1/2 from the run's seed. Two pending S on one patch cancel to Z (a Pauli) in every policy.
- **Drawn factory output** (`factory_output: random`): each checked attempt is drawn pass or fail when
  it ends; a failed attempt restarts and loses its inputs. With `expected`, an attempt's phases last
  their mean time and its errors are weighted by the pass probability, so they add up to those of the
  one attempt that passes.
- **S corrections are lazy:** applied only when the next operation on the patch does not commute with
  S. One left pending before a final Z measurement is never applied (correctly: it cannot change the
  result).
- **Factory and Y-preparation patches are live only while their unit works** (v1.3, decision 46). A
  finished state that finds the stock full stays live in its unit, which cannot start another.
- **A finished state is its unit's patch 0 under a new name**: it keeps that patch's place in the zone
  and its idle clock. A unit starting its next state brings fresh patches in from its slots.
- **Orders** are placed once before the first sweep and after every sweep. A unit takes one order at
  a time (two for units fed by a buffer, so their lower units can work ahead).
- **Packing:** first-fit decreasing by ions; operation groups first, then single patches.
- **Visit time:** a visit pays the CNOT layer if any group in it has one (a data CNOT, a gadget, or a
  pair of factory patches), the single-qubit layer if any has one, and the extra helper readout if any
  gadget is in it (layers run in parallel across groups).
- **Physical qubits** = peak live ions over the run (data + helper states and Y preparation + factory
  patches of the phases running at that moment).
- `rounds_per_cnot` and `n_buf` are implemented for the value 1 only; other values raise.
- **Skipping idle sweeps** (both schedulers, `skip_idle=True` by default): after an idle sweep (nothing
  ran, nothing happened in any factory, nothing was delivered, no patch relocated, the zone ended as
  it began) the next sweeps repeat it until a decoder window resolves or a factory reaches its next
  event (the end of a phase, a CNOT round). Those sweeps are accounted for without being rebuilt. In a
  repeated sweep every patch has waited the rest of the sweep since its last round, so each repeat adds
  the same errors. `tests/test_fast_forward.py` compares skipping on, off and traced: counts and
  structure are identical, times and errors agree to rounding (before v1.3 they were bit-identical;
  idle times now come from clock differences in a built sweep and from durations in a skipped one).
  Per-sweep records are kept only for traces; profile averages use running totals (Neumaier).
- **Speed (v1.3):** a point takes 2–4× longer than in v1.2, since every patch's round is priced at its
  own idle time and fewer sweeps repeat exactly; circuits with rotations are scheduled once per
  synthesis total.

## Errors

- **`P_mem` charges data patches only.** Helper states and factory patches add their rounds to the
  running error of a state, which is booked into `P_T` or `P_Y` when the state is consumed.
- **Each round is priced at the patch's own idle time**, also for factory patches and stored states.
- **Expected mode and input quality:** a 15-to-1 attempt lasts its mean time at the nominal pass
  rate (inputs at their cheap-formula error); if the inputs the run really had were worse, the unit's
  patches stay live for the difference in expected attempts, adding no error to the state.
- **Cultivation** uses the published figures at p = 10⁻³ unscaled (a warning is printed when `p_2q` is
  more than a factor 2 away), plus what waiting costs during the attempt and the growth rounds' `p_L`.
- **Cheap figures of a design** (output error, lead time, footprint), used for pruning, forecasts and
  lower bounds, take `p_L` at `p_2q` with no waiting and without the CNOT threshold penalty, so they
  are optimistic: pruning by need never drops a design that could pass.
- **Encoding pairs:** all 16 patches are paired in each of the four CNOT layers (an upper bound).
- **Y-basis readout:** 8 of the 15 code patches (half, rounded up) in every run.
- **Injected inputs** of a single-level 15-to-1 appear as patches at the consume step with error
  `p_inject` (`c_inj · p_2q`, decision 51b); injection attempts are not costed (as in the paper).

## Transport and decoder

- `t_load = 2·(t_hop·d·√N + t_split + t_merge + junctions·(t_junction_in + t_junction_out))` (v1.1,
  `route_model: flat`), with N the number of live patches; the per-trip primitives are paid once per
  crystal of the patch (`crystal_ions`; whole patch = once, the old `per_ion` = per ion). The tiled
  chip uses routed, pipelined trips instead (hardware.md, Layout).
- Reaction time uses a two-patch decoding graph (data + helper, `2d²` nodes) over `k` rounds. The
  throughput check uses one patch (`d²` nodes) against the shortest sweep.

## Tiled chip (v1.2)

- **Junction traffic** is counted at two groups only: a zone's `4z` entries (a phase's patches spread
  evenly) and the `T` corridor crossings of each tile border. Junctions inside a tile's corridors are
  assumed not to be shared within one phase.
- **Unload, then load** within a cycle (a full zone must empty before it fills); trips between tiles
  and deliveries are counted in the load phase.
- **Slots belong to patch indices.** A patch keeps its slot through measurement and re-initialisation;
  a traveller that stays takes the nearest free slot in its new tile and frees the old one; with no
  free slot it returns.
- **Deliveries** (factory tiles) are decided after production and usable from the next sweep; their
  border crossings count in that sweep's first load phase; their route time does not extend a phase
  (they run shelf to shelf, beside the zones).
- **Zone residency** (decision 34): helper patches carry unique internal labels (`Tstock#i`, `factory#u.j`,
  numbered as on the tiled chip) so the flat scheduler can tell which physical patches stay; traces
  show the plain names. With all transport times zero, the flat and tiled schedulers then agree exactly
  at `G = 1` (`tests/test_tiled.py`). Lower bounds use the shortest possible cycle: a gate period
  without cooling.
- **Placement fill:** a tile fills up to one visit's worth of data patches before others are used, and
  tiles without data stay idle, so a small circuit on a large `G` uses one tile (amendment to decision
  28, 2026-11-11).
- **`G = max`** counts only permanent helpers (factories per tile and Y preparation) against a visit;
  stock comes and goes.
- **Lower bound** on the tiled chip uses the shortest possible cycle: one gate period plus one
  ring-1 trip.

## Scan and skipping (v1.4)

- **Tile count:** `scan.tiles`; without it 1, 4, 16 and max on a generation file, the asked-for variant
  on an old file, else the file's own `G`. `G = max` is as many data tiles as one visit each needs.
- **Placement:** `scan.placement` lists the placements; `per_tile` and `factory_tiles` are the names in
  the code for distributed and centralized. Centralized is tried for each `n_F` in `scan.factory_tiles`
  that is below `G`. A model file without `scan.placement` keeps its `helper_placement` and counts
  `F_T` per tile (`F_T_total: false`).
- **Total `F_T`:** how many tiles hold factories depends on the placement, which depends on how much
  room factories take per tile; the tiled scheduler repeats sizing and placement until the count per
  tile is stable (at most six times), then spreads the total, the first tiles taking one more.
- **Order:** points are sorted by qubit floor, then runtime floor, then tile count, so a smaller
  distance of the same choices always comes first and smaller chips are tried before larger ones.
- **Floors** use counts that cannot exceed the schedule's: S corrections are left out, every tile is
  counted as holding Y units, and the qubit floor adds a factory phase only when patches are measured
  at the end (data is then live while factories work). With drawn factory output (`factory_output:
  random`) the supply, lead-time and error floors are left out, since a lucky run beats the mean.
- **Stop over budget (decision 66):** `P_mem + P_T + P_Y` only grows during a schedule, so both
  schedulers stop at the first sweep where it exceeds `ε − P_syn` (`error_limit`, set by
  `evaluate_point`). The point is rejected as "error over budget: stopped at sweep k"; its row holds
  the figures up to that sweep and no qubit figures. Not used when several runs are averaged or a
  trace is recorded. Accepted points are unaffected.
- **Counts:** points skipped, rejected for a zone too small or an error floor over budget are counted
  per job (`points` in the frontier file), not listed. A scheduled point that fell below its floors
  would be rejected as `INTERNAL` (none has been seen).
- **Profiles** are kept only for frontier points; a point clearly off the frontier drops its profile
  as soon as it is scheduled.

## Outputs

- **Lower bound:** max(critical-path depth × shortest visit, T supply time, Y supply time,
  reaction depth × `t_reaction`). Supply time = ⌈N / F⌉ × expected rounds × shortest visit.
- **Bottleneck shares:** traced back from the last operation through the dependency that finished
  last; each operation's own sweep counts as **zone**, its waits as zone, factory or reaction.
