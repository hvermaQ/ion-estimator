# Hardware model

Everything physical about the machine comes from a **hardware config file**. Each file is one
**generation** of a rule-based roadmap (below). The estimator does not sweep hardware parameters or
draw heatmaps; it runs one file at a time.

Every value carries its **provenance**: `measured` (from an experiment), `chosen` (our assumption) or
`computed` (derived from other values), plus a source.

All times are stored in **seconds** internally. Mixing µs and ms is the first bug to expect.

## Hardware generations (v1.4, design decisions 52-56, 59)

`configs/hardware/gen0.yaml` to `gen6.yaml`: **seven files, generations 0-6**, built by rules rather
than vendor projections, with no vendor or product names. They replace the vendor roadmap files (2025
measured, 2027 Sol, 2027 IonQ, 2029 Apollo, very optimistic), now in `configs/hardware/old_configs/`.

- **Generation 0** is today's measured machine: the values of `qccd_2025_measured.yaml` (Helios error
  rates, Pino et al. and Helios timings), `S` = 16, `c` = 2.
- **Rules per generation** (decisions 53, 56, 67): zone capacity `S` × 2; gate errors `p_1q` and `p_2q`
  × 1/2; every operation, transport, cooling and readout time × 1/√2 ≈ 0.71 (halved every two
  generations); coherence time `T2` × 2^(1/3) ≈ 1.26 (doubled every three generations); crystal size
  `c` × 2 every two generations. Held at generation 0: `A`, `p_th`, the decoder, `N_max` (large, 10⁶).
- **Files** (decision 54): each generation is an ordinary, written-out file, first produced by
  `scripts/make_generations.py` (which refuses to overwrite without `--force`), then editable by hand;
  a new file need not follow the rules. Each value states its origin (e.g. "generation 0 x (1/2)^3,
  rule 53", or its own source if edited). A `generation: n` line marks a generation file.
- **Chip** (decision 55): a file fixes the hardware limits (largest zone `S`, one crystal size `c`,
  errors, times, `N_max`). There are no `G` or `c` brackets; the solver chooses tile count, placement
  and factories per circuit ([inputs_outputs.md](inputs_outputs.md)).
- **Not modelled** (decision 62b): coolant ions; `S` and `c` count qubit ions only.
- The old files still load by name (`hardware_path` looks in `old_configs/` too), so stored batches
  and the older tests stay readable; `example_placeholder.yaml` stays for tests.

| gen | `S` (ions) | `p_2q` | times × | `c` (ions) | two patches fit up to |
|---|---|---|---|---|---|
| 0 | 16 | 7.9×10⁻⁴ | 1 | 2 | none |
| 1 | 32 | 4.0×10⁻⁴ | 0.71 | 2 | none (d = 3 needs 34) |
| 2 | 64 | 2.0×10⁻⁴ | 0.50 | 4 | d = 3 |
| 3 | 128 | 9.9×10⁻⁵ | 0.35 | 4 | d = 5 |
| 4 | 256 | 4.9×10⁻⁵ | 0.25 | 8 | d = 7 |
| 5 | 512 | 2.5×10⁻⁵ | 0.18 | 8 | d = 11 |
| 6 | 1,024 | 1.2×10⁻⁵ | 0.125 | 16 | d = 15 |

A patch holds `2d² − 1` ions; a transversal CNOT needs both patches in the zone. Under these rules
the old very optimistic file lands at about generation 6 (decision 59).

## Parameters

### Machine

| Symbol | Meaning | Unit | Used in |
|---|---|---|---|
| `N_max` | Machine size: total physical qubits available | ions | points above it are rejected (decision 17) |
| `S` | Zone capacity | ions | patches per visit; caps `d` |
| `t_max` (optional) | Maximum acceptable runtime | s | points above it are rejected |

`S` is a property of the machine, so it lives here. The solver scans only our choices for a given
machine. Each point reports the zone it actually used (its fullest visit); zone size itself is not
scanned (decision 58: a smaller zone never lowers qubits). Tile count is scanned per point
(`scan.tiles`; 1, 4, 16 and max on a generation file), and crystal size is one value per generation.

### Layout (design decisions 27, 31, 33, 55)

| Symbol | Meaning | Unit |
|---|---|---|
| `G` | Tiles on the chip, each one gate zone of `S` ions with its shelves; an integer, or `max` (enough tiles that each tile's patches fit in one visit) | — |
| `crystal_ions` (`c`) | Ions moved together through a junction; a patch crosses as `⌈(2d²−1)/c⌉` crystals, one after another; `patch` = the whole patch as one crystal | ions |

A generation file gives one `crystal_ions` value (rule 56) and no `G`: the tile count is the solver's
choice. Loading it gives `G = 1` and that crystal size under the file's own name.

*Older files (`old_configs/`)* give a **bracket** for each (`G: [1, 4, 16, max]`, `crystal_ions: [2, 4]`).
`hardware_variants(path)` expands such a file into its variants, named `<file>__G<G>_c<c>`, with the
v1.1 reference (`G = 1`, whole patch) first; loading it without a variant gives that reference.
`run_estimate.py --G 4 --crystal-ions 2` picks one variant, and the solver then keeps that tile count.
The old `transport_scaling` key still loads (`per_crystal` = whole patch, `per_ion` = `c = 1`).

With `route_model: routed` (the tiled scheduler) a one-way trip over `m` slots is
`t_split + m·d·t_hop + (m+1)·t_cross + t_merge + (k−1)·t_interval`, with `t_cross = t_junction_in +
t_junction_out`, `k` the crystals of the patch and `t_interval = max(t_cross, t_split, t_merge)`: the
crystals follow each other along the route, so after the first the slowest stage sets the pace. A move
phase also waits for its busiest zone entry or tile border: `t_split + t_merge + n·k·t_interval` for
`n` patches through one junction. With `route_model: flat` (v1.1) `c` multiplies the per-trip
primitives instead, without pipelining, and only `G = 1` runs.

### Gates, measurement, reset

| Symbol | Meaning | Unit | Used in |
|---|---|---|---|
| `p_1q` | Single-qubit gate error | – | kept for v1.5's fitted noise model |
| `p_2q` | Two-qubit gate error | – | `p_eff` (v1 uses it for all operations); injection error `c_inj · p_2q` (decision 51b) |
| `t_1q` | Time of one single-qubit layer | s | round (2 per round), H, X-basis readout |
| `t_2q` | Time of one two-qubit gate | s | `t_layer` |
| `t_reposition` | Time to move ions into the next layer's pairs inside the zone | s | `t_layer`; can be 0 |
| `t_measure` | Time to read out (ancillas, or a patch's data qubits) | s | once per visit |
| `t_reset` | Time to reset measured qubits to `|0⟩` | s | once per visit; initialization |

Measurement and reset error rates are not in v1; they arrive with the fitted noise model (v1.5).

### Transport and cooling

| Symbol | Meaning | Unit |
|---|---|---|
| `t_hop` | Shuttle an ion crystal one segment | s |
| `t_split`, `t_merge` | Split a crystal / merge two crystals | s |
| `t_junction_in`, `t_junction_out` | Enter / leave a junction | s |
| `t_cool` | Recool ions after transport, before gates | s |

Cooling is explicit because shuttling heats ions and recooling is a large share of QCCD runtime.
Closed-form estimators usually leave it out.

### Memory and decoding

| Symbol | Meaning | Unit | Used in |
|---|---|---|---|
| `T2` | Coherence time of a stored ion | s | idle error `idle / T2`, per patch |
| `α_dec`, `β_dec` | Decoder timing fit: `t_decode = α_dec · N^β_dec` per round | s, – | [decoder.md](decoder.md) |
| `t_comm` | Round trip between machine and decoder | s | reaction time |
| `t_compute` | Classical processing after decoding | s | reaction time |

### Code performance

| Symbol | Meaning | Used in |
|---|---|---|
| `A` | Prefactor of the logical error formula | `p_L` |
| `p_th` | Threshold | `p_L` |

`A` and `p_th` depend on the noise model, so they are hardware-specific. v1 takes them from the
config; v1.5 fits them with Stim to our round under ion noise.

## Timing formulas

**Layer times**

```
t_layer = t_2q + t_reposition          one two-qubit layer
round   = 2·t_1q + 4·t_layer           basis change, 4 CNOT layers, basis change
```

`t_reposition` is paid once per layer, not per gate: gates within a layer run together, but partners
change between layers (each ancilla meets a different data qubit), so all pairs are moved at once.

**Visit time**

```
t_visit = t_load(d, N) + t_cool + (layer time) + t_measure + t_reset
```

where the layer time is a round, plus one `t_layer` per transversal CNOT, plus one `t_1q` per H or
X-basis readout in that visit. `t_load`, `t_cool`, `t_measure` and `t_reset` are paid once per visit,
whatever it contains.

**Sweep time**

```
t_sweep = sum of t_visit over the visits that give every live patch one round
```

**Transport, `t_load(d, N)`** (decision 16)

`t_load` covers moving the visit's patches from the shelf into the zone and back (segments, junctions
and the chip layout the model assumes: [architecture.md](architecture.md#the-chip-segments-junctions-zones)).
It is a formula, not a constant, because:

- trips get longer as the machine grows (the worst case is about `√N` patch widths to the zone,
  `N` being the number of patches);
- a patch of `2d² − 1` ions may cost more to move than one crystal (Quanti's open question: does
  moving 16 ions cost 1× or 16×?).

The proposed form is:

```
t_load = n_hops·t_hop + n_split·t_split + n_merge·t_merge + n_junction·(t_junction_in + t_junction_out)
```

with the counts `n_…` functions of `d`, `N` and `transport_scaling`. The exact counting functions are
fixed when the transport module is implemented; the worst-case hop count, `d·√N`, is the starting
point.

## Config file format

One YAML file per generation, in `configs/hardware/`. Each parameter has a value, a unit, a
provenance and a source. The skeleton (see `gen0.yaml` for a filled file):

```yaml
name: gen0
description: Hardware generation 0 (today's measured machine)
generation: 0                             # marks a generation file (decision 52)

machine:
  N_max:   {value: null, unit: ions, provenance: measured, source: ""}
  S:       {value: null, unit: ions, provenance: chosen,   source: ""}

layout:                                   # one crystal size; the tile count is the solver's choice
  crystal_ions: {value: 2, unit: ions, provenance: chosen, source: ""}

gates:
  p_1q:         {value: null, unit: "",  provenance: measured, source: ""}
  p_2q:         {value: null, unit: "",  provenance: measured, source: ""}
  t_1q:         {value: null, unit: us,  provenance: measured, source: ""}
  t_2q:         {value: null, unit: us,  provenance: measured, source: ""}
  t_reposition: {value: null, unit: us,  provenance: chosen,   source: ""}
  t_measure:    {value: null, unit: us,  provenance: measured, source: ""}
  t_reset:      {value: null, unit: us,  provenance: measured, source: ""}

transport:
  t_hop:            {value: null, unit: us, provenance: measured, source: ""}
  t_split:          {value: null, unit: us, provenance: measured, source: ""}
  t_merge:          {value: null, unit: us, provenance: measured, source: ""}
  t_junction_in:    {value: null, unit: us, provenance: measured, source: ""}
  t_junction_out:   {value: null, unit: us, provenance: measured, source: ""}
  t_cool:           {value: null, unit: us, provenance: measured, source: ""}

memory:
  T2: {value: null, unit: s, provenance: measured, source: ""}

decoder:
  alpha_dec: {value: null, unit: s, provenance: chosen, source: "Khalid et al. fit"}
  beta_dec:  {value: null, unit: "", provenance: chosen, source: "Khalid et al. fit"}
  t_comm:    {value: null, unit: us, provenance: chosen, source: "assumption: round trip between machine and decoder"}
  t_compute: {value: null, unit: us, provenance: chosen, source: ""}

code:
  A:    {value: null, unit: "", provenance: chosen, source: ""}
  p_th: {value: null, unit: "", provenance: chosen, source: ""}
```

Units in the file are for readability; the loader converts everything to seconds.

## Orientation ranges

Order-of-magnitude ranges for trapped ions, for orientation
only (not defaults):

| Quantity | Range |
|---|---|
| Single-qubit gate time | ~1–100 µs |
| Two-qubit gate time | ~10–200 µs |
| Single-qubit gate error | ~10⁻⁵–10⁻³ |
| Two-qubit gate error | ~10⁻⁴–10⁻³ |
| Readout time | ~50–500 µs |

Roadmap files should reason from hardware roadmaps and first principles rather than anchor on a single
existing machine; Helios (arXiv:2511.05465) is a measured anchor, not the template.
