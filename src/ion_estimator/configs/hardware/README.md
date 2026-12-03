# Hardware files

## Generations (v1.4, design decisions 52-56, 59)

`gen0.yaml` to `gen6.yaml` are the hardware files in use: generations of a rule-based roadmap, with no
vendor projections or product names. Generation 0 is today's measured machine. Per generation: zone
capacity `S` × 2, gate errors `p_1q` and `p_2q` × 1/2, every operation, transport, cooling and readout
time × 1/√2, coherence time `T2` × 2^(1/3) (doubled every three generations: 110 s at generation 0,
220 s at 3, 440 s at 6); crystal size `c` × 2 every two generations. Held: `A`, `p_th`, the decoder,
`N_max`. `p_1q` and `T2` were held until decision 67 (2026-11-14). Coolant ions are not modelled.

| gen | `S` (ions) | `p_2q` | times × | `c` (ions) | two patches fit up to |
|---|---|---|---|---|---|
| 0 | 16 | 7.9×10⁻⁴ | 1 | 2 | none |
| 1 | 32 | 4.0×10⁻⁴ | 0.71 | 2 | none (d = 3 needs 34) |
| 2 | 64 | 2.0×10⁻⁴ | 0.50 | 4 | d = 3 |
| 3 | 128 | 9.9×10⁻⁵ | 0.35 | 4 | d = 5 |
| 4 | 256 | 4.9×10⁻⁵ | 0.25 | 8 | d = 7 |
| 5 | 512 | 2.5×10⁻⁵ | 0.18 | 8 | d = 11 |
| 6 | 1,024 | 1.2×10⁻⁵ | 0.125 | 16 | d = 15 |

The files were written by `scripts/make_generations.py` and are ordinary files from then on: edit any
value by hand (and say so in its source), or add a file that follows no rule. The script refuses to
overwrite them without `--force`. A file fixes the hardware limits only; the solver chooses the chip
(tiles, factory placement and count) per circuit. Generation 0's values and their sources are those of
`old_configs/qccd_2025_measured.yaml`, described below.

`example_placeholder.yaml` is not a generation: illustrative values used by the tests.

## Older files (`old_configs/`)

The vendor roadmap files used up to v1.3, kept so stored batches and older tests stay readable; they
still load by name. The rest of this page describes them, and its Toffoli figures predate v1.3.

One file per point. Every value carries its provenance and source inside the file; this page compares
them. All four share the same operation, transport and cooling times (measured today), because
roadmaps claim faster operation without giving numbers.

| | 2025 measured | 2027 Sol roadmap | 2027 IonQ roadmap | 2029 Apollo roadmap |
|---|---|---|---|---|
| File | `qccd_2025_measured.yaml` | `qccd_2027_sol_roadmap.yaml` | `qccd_2027_ionq_roadmap.yaml` | `qccd_2029_apollo_roadmap.yaml` |
| Machine size `N_max` | 10⁶ (assumed large; Helios has 98) | 10⁶ (Sol roadmap: 192) | 10⁶ (roadmap: 10,000) | 10⁶ (roadmap: "thousands") |
| Zone capacity `S` | 16 (Helios batch) | 100 (assumed) | 200 (assumed) | 200 (assumed) |
| Layout brackets (v1.2) | `G` 1, 4, 16, max; `c` 2, 4 | same | same | same |
| `p_2q` | 7.9×10⁻⁴ (Helios) | 2×10⁻⁴ (Sol target) | 1×10⁻⁴ (99.99% target) | 1×10⁻⁴ (Apollo target) |
| `p_1q` | 2.5×10⁻⁵ (Helios) | same | same | same |
| Decoder | FPGA fit | FPGA fit | FPGA fit | ASIC fit |

Shared values:

| Parameter | Value | Source |
|---|---|---|
| `t_1q` | 5 µs | Pino et al. 2021, Table 3 |
| `t_2q` | 70 µs | Helios |
| `t_reposition` | 614 µs | split + combine + intrazone shift (Pino) + post-gate cooling 300 µs (Helios) |
| `t_measure`, `t_reset` | 120 µs, 10 µs | Pino et al., Table 3 |
| `t_hop`, `t_split`, `t_merge` | 58, 128, 128 µs | Pino et al., Table 2 |
| `t_junction_in`, `t_junction_out` | 100 µs each | Jones & Murali Table 1 (from Gutiérrez et al. 2019) |
| `t_cool` | 2,050 µs | Pino et al.: Doppler + two sideband stages |
| `T2` | 110 s | computed from Helios's memory error, 5×10⁻⁴ per ~55 ms layer |
| `t_comm`, `t_compute` | 10 µs, 5 µs | assumed (round trip between machine and decoder); compute assumed |
| `A`, `p_th` | 0.03, 0.01 | Fowler et al. 2012 (uniform noise; ion fit is v1.5) |

**Cooling check (2026-11-11).** A visit pays `t_cool` once (after loading) and 300 µs inside each of
the four re-pairing steps. This is not double counting: Helios (Ransford et al., Sec. II.3) merges ions
into gate-zone crystals after transport and ground-state cools them (sideband cooling, ~3 ms), then
after each in-zone shift between gates applies "a small (∼300 μs) additional amount of cooling". Our
2,050 µs per visit (Pino et al.) is, if anything, below Helios's ~3 ms. Helios also spreads cooling over
separate zones so it overlaps with gating, which a multi-zone model (v1.2) could capture.

Machine size is assumed large (10⁶ ions) in every file, so it never limits a point; each file's
roadmap figure is kept in its source note.

What each point shows with the default model on a Toffoli:

- **2025:** every point rejected: a d=3 patch (17 ions) does not fit a 16-qubit batch. Running this
  architecture needs gate zones that hold whole patches.
- **2027 Sol** (`p_2q` = 2×10⁻⁴, 100-ion zone): accepted at d=5 only (d=3 is over the memory budget);
  frontier 392 qubits / 2.3 s and 490 qubits / 1.6 s, factory-limited.
- **2027 IonQ and 2029 Apollo** (`p_2q` = 10⁻⁴, 200-ion zone): accepted from d=3; frontier
  144 qubits / 0.58 s and 186 qubits / 0.36 s. The two are identical for a Toffoli because only the
  decoder differs, and it does not bind.

## Very optimistic machine (`qccd_very_optimistic.yaml`)

An upper bound, not a roadmap point. Each parameter takes the best value demonstrated anywhere, in its own
experiment, or a value 5–10× better than today's where nothing is demonstrated. These records come from
different ions, traps and groups and have never been shown together; the fast gate below had 99.8%
fidelity, not 10⁻⁵.

| Parameter | Value | Source |
|---|---|---|
| `S` | 1,000 ions | assumed: two d = 15 patches fit |
| `p_2q` | 1×10⁻⁵ | assumed: 10× below the best demonstrated 99.99% (IonQ / Oxford Ionics, Oct 2025) |
| `p_1q` | 1.5×10⁻⁷ | Smith et al., PRL 134, 230601 (2025) |
| `t_2q` | 1.6 µs | Schäfer et al., Nature 555, 75 (2018) |
| `t_1q`, `t_reset` | 1 µs, 2 µs | assumed: 5× faster than measured |
| `t_reposition` | 118 µs | split + merge + hop (Bowler et al. 2012), no re-cooling |
| `t_measure` | 11 µs | Crain et al., Commun. Phys. 2, 97 (2019) |
| `t_hop`, `t_split` (= `t_merge`) | 8 µs, 55 µs | Bowler et al., PRL 109, 080502 (2012) |
| `t_junction_in`, `t_junction_out` | 20 µs each | assumed: 5× faster than 100 µs |
| `t_cool` | 200 µs | assumed: 10× faster than measured |
| `T2` | 3,600 s | Wang et al., Nat. Commun. 12, 233 (2021): estimated > 1 hour |
| Decoder | ASIC fit; `t_comm`, `t_compute` 1 µs each | assumed |

One visit takes about 1.0–1.4 ms (d = 3–25), against 6–9 ms with today's timings. A Toffoli runs at
d = 3 in 144 qubits and 96 ms (Apollo: 0.58 s). Cultivation figures are published at p = 10⁻³ and are
used unscaled here (the code warns), so factory output error on this file is pessimistic.

`example_placeholder.yaml` is not a roadmap point: illustrative values used by the tests.

Sources: Ransford et al., Helios, arXiv:2511.05465; Pino et al., arXiv:2003.01293 (Nature 2021);
Jones & Murali, arXiv:2510.23519; Khalid et al., arXiv:2511.10633; Quantinuum roadmap (Sol 2027,
Apollo 2029) as reported in roadmap coverage and arXiv:2509.09882; IonQ / Oxford Ionics roadmap
(2025 analyst day).

## Erasure, ion loss and leakage (v1.7, design decision 72)

An optional `loss` section; without it a file has none of these (results as before). No generation file
sets them yet: no rates are sourced, so they are scanned as placeholders (provenance `chosen`).

```yaml
loss:
  p_erase:       {value: 0.0, unit: "", provenance: chosen, source: "..."}   # heralded erasure per qubit per
                                                                           # two-qubit gate and per round
  loss_rate:     {value: 0.0, unit: "1/s", provenance: chosen, source: "..."} # ion loss per ion per second
  t_reload:      {value: 0.0, unit: ms, provenance: chosen, source: "..."}   # replace a lost ion
  t_leak_detect: {value: 0.0, unit: us, provenance: chosen, source: "..."}   # added to the reaction time
```

`p_erase` scales every round's `p_L` (`erasure.py`: the simulated factor table with `--fits`, otherwise
the upper figure `(1 + p_erase/p_2q)^((d+1)/2)`). `loss_rate` and `t_reload` give, after scheduling, the
expected losses, a runtime bracket and the reservoir ions per tile; they do not change which points are
accepted. Rate units: `1/s`, `1/min`, `1/h`.
