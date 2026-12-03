# Inputs, solver and outputs

## Four inputs

| Input | Where it lives | Contents |
|---|---|---|
| **Hardware config** | `configs/hardware/`, one file per generation (`gen0` to `gen6`, see [hardware.md](hardware.md)) | everything about the machine: `N_max`, `S`, error rates, gate, transport, cooling, readout and reset times, `T2`, decoder parameters, `A`, `p_th` ([hardware.md](hardware.md)) |
| **Model config** | `configs/model/` | our modeling choices, each with provenance (below) |
| **Circuit** | Qiskit `QuantumCircuit` or OpenQASM file, QIR text (`.ll`), JSON gate list, or a built-in | gates, counts, dependency DAG |
| **Scan variables** | owned by the solver | `d`, `F_T`, `F_Y`, the synthesis total `P_syn`; with a catalogue the factory design; on the tiled chip the tile count, the factory placement and the number of factory tiles |

Keeping hardware and model choices in separate files lets the same machine be run under different
assumptions, and the other way round.

### Model config contents

| Choice | Default | Provenance |
|---|---|---|
| Total error budget `ε` | to set per run | chosen |
| Synthesis totals (`scan.synthesis_share`) | a tenth, a third and half of ε, tried when the circuit has rotations (decision 48). There is no budget split: one budget for the scheduled errors (decision 37) | chosen |
| Factory type | `cultivation`, or `distillation` with `levels` 1–3; or a `factory.catalogue` of designs to try (`configs/model/catalogue.yaml`) | chosen |
| Factory details | `rounds_per_attempt`, `escape_rounds` (cultivation); `growth_rounds`, `c_out`, `c_rej`, `lower_units`, `level_distances` (distillation) | chosen, [factories.md](factories.md) |
| Injection error factor `c_inj` | 1: an injected T state has error `c_inj · p_2q` (injection design, 15-to-1 inputs) | chosen, decision 51b |
| Just in time (`just_in_time`) | `true`: a factory starts a state only on forecast demand; `false`: every unit always producing | chosen, decision 38 |
| Rotation-synthesis model | Ross–Selinger or Beverland et al. | chosen |
| `rounds_per_CNOT` | 1 | chosen, from Zhou et al. |
| `n_buf` (buffer rounds before helper readout) | 1 | chosen, from Turner et al. |
| `k` (decode window for the T gadget) | 3 | chosen, from Turner et al. (`n_sep`) |
| `α_th` (threshold penalty per CNOT) | 1/6 | chosen, from Zhou et al.; needs an ion fit |
| Maximum helper stock (`max_stock`) | waiting states of each kind, per zone; a design choice, not scanned | chosen, decision 50 |
| Scheduling policy | greedy, critical-path priority | chosen |
| S corrections (`s_correction_policy`) | `alternate` (expected value); `always`; `random` (drawn per T) | chosen |
| Factory output (`factory_output`) | `expected` (mean rounds); `random` (attempts drawn, after Quration) | chosen |
| Seeds (`sampling.seeds`, `base_seed`) | 20 from seed 0; used only when something is random | chosen |
| Route model (`layout_model.route_model`) | `flat`: the v1.1 scheduler (one zone, `d·√N` trips); `routed`: the tiled scheduler (`tiled.py`); model files `tiled*.yaml` use it | chosen |
| Helper placement (`layout_model.helper_placement`) | older model files only (`tiled*.yaml`): one fixed placement, `per_tile` or `factory_tiles`, with `F_T` counted per tile. `roadmap.yaml` scans the placement instead (`scan.placement`, decision 57) | chosen, decision 30 |
| Zone residency (`zone_residency`) | `true`: patches in a zone's next visit stay there (no unload, reload or post-transport cooling); `false`: the v1.1 behaviour, every patch leaves after every round | chosen, decision 34 |
| Placement window (`layout_model.placement_window`) | `all` (whole circuit) or a number of upcoming operations | chosen, decision 28 |

### Circuit input

- **Qiskit**: a `QuantumCircuit`, or an OpenQASM 2/3 file read through Qiskit. Gates outside the
  supported set are rewritten by `qiskit.transpile` at optimization level 0 (decomposition, no
  optimization).
- **QIR**: base-profile text (`.ll`): straight-line `__quantum__qis__*` calls on static qubits.
- **JSON** gate lists and **built-ins** (Toffoli, CCZ, GHZ, multi-controlled X, QFT, Cuccaro adder),
  so tests run without any framework.

Details and the remaining simplifications: [implementation_notes.md](implementation_notes.md).

## The solver: a scan

| Scan variable | Values | Decision |
|---|---|---|
| Synthesis total `P_syn = N_R·ε_syn` | `scan.synthesis_share` × ε, only for circuits with rotations; each value is lowered on its own (it fixes the T gates per rotation) | 48 |
| Factory design | the catalogue's entries, pruned by need and dominance before scheduling; one design without a catalogue | 45 |
| `d` | `scan.d` | |
| `F_T`, `F_Y` | `scan.F_T`, `scan.F_Y` | |
| Factory tiles | `scan.factory_tiles`, with `helper_placement: factory_tiles` | 30 |
| Tile count `G` | `scan.tiles` (tiled chip); empty = 1, 4, 16 and max on a generation file | 49, 55 |
| Placement, `n_F` | `scan.placement` (distributed, centralized) and `scan.factory_tiles` | 57 |

The table is the short form; the section "Scan, outputs and storage (v1.4)" below gives the current
rules, including which points are skipped. Zone size is not scanned (decision 58): zone capacity is not
counted in qubits, so a smaller zone never wins. Each point reports the zone it actually used.
`configs/model/roadmap.yaml` is the model that scans everything; the older model files fix the
placement and, where flat, the single zone.

Each point is scheduled, then **rejected** if any of these fails:

- `P_mem + P_T + P_Y` exceeds `ε − P_syn`;
- physical qubits exceed `N_max`;
- runtime exceeds `t_max` (if set);
- the decoder throughput check fails;
- a patch or helper does not fit in the zone, or the schedule stalls (for example a factory whose
  inputs are too poor to pass its check).

A scan, not a pipeline: each point is evaluated directly, which copes with error curves that are not
monotonic in d.

## Outputs

### The Pareto frontier

Among the points that pass, keep those where no other point has both fewer physical qubits and a
shorter expected runtime.

Hypothetical example:

| Point | d | F_T | F_Y | Qubits | Runtime | On the frontier? |
|---|---|---|---|---|---|---|
| a | 3 | 1 | 1 | 200 | 10 s | yes: fewest qubits |
| b | 3 | 2 | 1 | 240 | 7 s | yes |
| c | 3 | 4 | 2 | 330 | 8 s | no: b has fewer qubits and is faster |
| d | 5 | 2 | 1 | 600 | 9 s | no: b beats it on both |

Point c is the effect the estimator is built to find: more factories made the run **slower**, because
their patches lengthened every sweep. With one zone, frontiers may be short; that is a result, not a
bug.

### Reported for each frontier point

| Output | Contents |
|---|---|
| Physical qubits | the peak (most ions holding patches at once), split into data, factory, Y units and stock; the time-weighted average (`avg_qubits`); the chip size in trap places (`chip_places`) |
| Expected runtime | when the last operation finishes; with random draws, the mean over seeds, with `runtime_spread` (min, median, p90, max, std) and `n_seeds` |
| Tiled chip (`route_model: routed`) | `layout` (tiles used: data, factory, idle; zone and tile size in slots; crystals per patch), `transport_share`, `n_cross_tile`, `factory_tiles`; the result file names the layout variant (`hardware`, `hardware_base`, `layout_variant`) |
| Lower bound | `max(critical path, T count ÷ supply rate, reaction depth × t_reaction)` |
| Bottleneck shares | zone / factory / reaction, e.g. "60% reaction, 30% zone, 10% factory" |
| Error shares | e.g. "P_mem 70%, P_T 25%, P_syn 5%" (composition, not limits), with `P_mem` split into idle and active |
| Time profiles | live patches, zone occupancy, magic and Y consumption: average and peak |
| Schedule trace | every visit, for debugging and visualisation |
| Factory design, T per rotation | the catalogue entry the point used; the T gates per rotation at its `P_syn` |
| Qubit profile | live ions over time, `[start, data, factory, y_units, stock]` segments (frontier points) |
| Blueprint | generation, placement, `n_F`, total `F_T`; zone size and the zone actually used (fullest visit), tiles, factory design and count, Y units, d: read across the frontier, the machine the algorithm needs |
| Chip figure | `scripts/draw_chip.py --result <file>` draws each frontier point's chip from its blueprint (no scheduling), with the slots kept for factory patches outlined; `--gallery <hardware file>` draws the chips a machine allows |

Details: [scheduler.md](scheduler.md) and [error_model.md](error_model.md).

## Scan, outputs and storage (v1.4)

Design decisions 55, 57, 58 and 60-64, built 2026-11-13.

### Scan

| Variable | Values | Decision |
|---|---|---|
| `d`, factory design, `F_Y`, `P_syn` | as above | 45, 48 |
| Tile count `G` | scanned per point (1, 4, 16, max); not a hardware bracket | 55 |
| Placement | scanned: *distributed* (factories in every tile, today's `per_tile`) or *centralized* (all on `n_F` central tiles, today's `factory_tiles`); `helper_placement` leaves the model config | 57 |
| `n_F` | 1, 2, 4, ... up to `G` − 1, centralized only (factories on one tile share its zone) | 57 |
| `F_T` | the chip's **total** number of T factories (`roadmap.yaml`: 1, 2, 3, 4, 6, 8, 12, 16, 24, 32), not a count per tile; distributed spreads them evenly (some tiles one more when it does not divide) and needs at least one per data tile, else the point is rejected | 57, 64 |
| `F_Y` | stays per data tile (Y preparation sits beside each zone) | 57 |
| Zone size | **removed** (`scan.zone_patches`): a smaller zone never lowers qubits | 58 |

**Skipping points (decisions 60, 64).** Points run cheapest first, and a point is not scheduled when:

1. *Its floors are beaten.* Before scheduling, a point has floors: qubits ≥ peak live data patches ×
   ions per patch + the largest phase of its factory's top unit; runtime ≥ the scheduler's lower bound
   (critical path, T count ÷ supply rate, reaction depth) and ≥ the factory's lead time. It is
   skipped when an accepted point has fewer qubits and a shorter runtime than both floors.
2. *The same choices were accepted at a smaller distance.* A larger `d` adds qubits and never shortens
   the schedule (larger patches, fewer per visit, longer trips and factory phases).
3. *Its error floor is over budget:* one round per operation at `p_L(p_2q)`, plus each magic state at
   its design's best output, already exceeds `ε − P_syn`.
4. *Two patches do not fit the zone* at its distance.
5. *Its factory check already failed with fewer patches.* A schedule is rejected at once when a
   checked factory run's pass probability falls to its floor (10⁻³): its inputs are too poor. The same
   design, placement and tile count is then not scheduled at a larger distance or with more factories,
   which only lengthen the sweeps. Points with fewer factories are scheduled first.

Cases 1 and 2 are counted as *skipped*, 3, 4 and 5 as *rejected, not scheduled*. None is listed point by
point. Compared against the full scan on eight circuit × generation cases, the frontier was identical
(`tests/test_decisions_52_63.py` keeps three). `scan.skip_dominated: false` schedules everything.
With drawn factory output the supply and error floors are left out.

A scheduled point is also *stopped* at the first sweep where its error total `P_mem + P_T + P_Y`
exceeds `ε − P_syn` (decision 66): the total only grows, so the point is already rejected. Its row in
the points table reads "error over budget: stopped at sweep k" and holds the sweeps, runtime and error
parts up to that sweep, with no qubit figures. This always applies to single runs; `skip_dominated`
does not switch it off.

**Tie-break (decision 62a).** When two choices give the same qubits and runtimes within 5%, the smaller
chip is kept, so the solver does not buy a large chip for nothing.

### Outputs (decisions 61, 62)

*Per frontier point:*
- peak physical qubits (the headline, decision 46), split four ways: data patches, T factories at
  work (`factory`), Y-preparation units at work (`y_units`), and finished magic and Y states waiting
  (`stock`);
- average live qubits (time-weighted; × runtime = qubit-seconds), reported, not optimized;
- chip size in trap places, ions (zone places × `G` + storage slots × ions per patch), reported, not
  optimized;
- runtime, with its spread when draws are on;
- `P_fail` split into `P_mem`, `P_T`, `P_Y`, `P_syn`;
- blueprint: generation, `d`, `G`, placement, `F_T`, `n_F`, `F_Y`, factory design, zone used;
- bottleneck shares;
- the full qubit-usage profile over time (`[start, data, factory, y_units, stock]` segments), at most ~1,000
  samples with the peak kept exactly;
- a chip figure, drawn on demand later from the blueprint (`draw_chip.py --result`), frontier points only.

*Per circuit × generation:* the frontier, its smallest and fastest points, and counts of points
scheduled, skipped and rejected by reason.

*Per batch:* a circuit × generation table with the first generation each circuit runs
in, and the smallest and fastest frontier points per generation (`summary/generations.md`). The plot
per circuit with every generation's frontier, and any interactive presentation (a frontier showing a
point's figures and profile on hover), are left for later.

Not modelled: coolant ions (decision 62b); "qubits" means qubit ions holding patches, not chip size.
The qubit-runtime trade-off comes from `F_T`, factory design, `F_Y` and weakly `d`; tiles, placement
and zone move runtime only.

### Storage (decision 63)

```
runs/results/<name>_<date>/
  inputs/                      configs and circuits used (provenance)
  frontier/<circuit>/<hardware>.json   e.g. gen3.json: every frontier point in full, with its qubit
                               profile, and the job's point counts
  points.csv.gz                one row per scheduled point of every job: scan values, peak and
                               average qubits, runtime, chip size, P_fail parts, accepted, reason
  summary/                     generations.md/.csv, frontier_points.csv, jobs.csv, README.md
  logs/, status.txt, DONE      as now
```

Skipped points are counted, not listed; chip figures are not stored. Each job writes
`points/<job>.csv`; `scripts/summarize_runs.py` collects them into `points.csv.gz` and writes
`summary/`. A single estimate outside a batch (`run_estimate.py` without `--batch-dir`) still writes
one JSON with its frontier and every scheduled point.
