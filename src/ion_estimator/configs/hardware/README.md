# Hardware files

A hardware file describes one machine: its size, gate-zone capacity, error rates, operation and
transport times, coherence and decoder. Pass one to the estimator by name (`--hardware gen3`) or by path.
Every value in a file carries its provenance (`measured`, `computed` or `chosen`) and its source.

| File | Use |
|---|---|
| `gen0.yaml` to `gen6.yaml` | The generations of a rule-based roadmap, below. Use these. |
| `example_placeholder.yaml` | Illustrative values for the tests, not a real machine. It is the default when `--hardware` is left out. |
| `old_configs/` | Earlier vendor-roadmap files, kept so older results stay readable; see [old_configs/README.md](old_configs/README.md). |

## Generations

`gen0.yaml` to `gen6.yaml` follow simple rules, with no vendor projections or product names.
Generation 0 is today's measured machine. Each later generation:

- doubles the zone capacity `S` (how many ions a gate zone holds);
- halves the gate errors `p_1q` and `p_2q`;
- multiplies every operation, transport, cooling and readout time by 1/√2;
- multiplies the coherence time `T2` by 2^(1/3), so it doubles every three generations (110 s at
  generation 0, 220 s at 3, 440 s at 6);
- doubles the crystal size `c` every two generations.

The surface-code constants `A` and `p_th`, the decoder and the machine size `N_max` stay the same.
Coolant ions are not modelled.

| gen | `S` (ions) | `p_2q` | times × | `c` (ions) | two patches fit up to |
|---|---|---|---|---|---|
| 0 | 16 | 7.9×10⁻⁴ | 1 | 2 | none |
| 1 | 32 | 4.0×10⁻⁴ | 0.71 | 2 | none (d = 3 needs 34) |
| 2 | 64 | 2.0×10⁻⁴ | 0.50 | 4 | d = 3 |
| 3 | 128 | 9.9×10⁻⁵ | 0.35 | 4 | d = 5 |
| 4 | 256 | 4.9×10⁻⁵ | 0.25 | 8 | d = 7 |
| 5 | 512 | 2.5×10⁻⁵ | 0.18 | 8 | d = 11 |
| 6 | 1,024 | 1.2×10⁻⁵ | 0.125 | 16 | d = 15 |

The last column matters: a logical gate needs two patches in the zone at once, so generations 0 and 1
reject every point, and the largest code distance a generation can use is the one in this column.

A file fixes the hardware limits only; the solver chooses the chip (tiles, factory placement and count)
for each circuit. The files were written by `scripts/make_generations.py` (in a clone) and are ordinary
files from then on: edit any value by hand (and say so in its source), or add a file that follows no
rule. The script refuses to overwrite them without `--force`.

### Generation 0 values and sources

| Parameter | Value | Source |
|---|---|---|
| `N_max` | 10⁶ ions | assumed large, so it never limits a point (Helios has 98 qubits) |
| `S` | 16 ions | Helios: the logic region processes batches of up to 16 qubits |
| `p_2q`, `p_1q` | 7.9×10⁻⁴, 2.5×10⁻⁵ | Helios |
| `t_1q` | 5 µs | Pino et al. 2021, Table 3 |
| `t_2q` | 70 µs | Helios |
| `t_reposition` | 614 µs | split + combine + intrazone shift (Pino) + post-gate cooling 300 µs (Helios) |
| `t_measure`, `t_reset` | 120 µs, 10 µs | Pino et al., Table 3 |
| `t_hop`, `t_split`, `t_merge` | 58, 128, 128 µs | Pino et al., Table 2 |
| `t_junction_in`, `t_junction_out` | 100 µs each | Jones & Murali Table 1 (from Gutiérrez et al. 2019) |
| `t_cool` | 2,050 µs | Pino et al.: Doppler + two sideband stages |
| `T2` | 110 s | computed from Helios's memory error, 5×10⁻⁴ per ~55 ms layer |
| Decoder | FPGA fit | Khalid et al., collision clustering on FPGA |
| `t_comm`, `t_compute` | 10 µs, 5 µs | assumed (round trip between machine and decoder; post-processing) |
| `A`, `p_th` | 0.03, 0.01 | Fowler et al. 2012, uniform noise; `--fits` replaces them with values fitted to this noise model |

**Cooling.** A visit to the gate zone pays `t_cool` once (after loading) and 300 µs inside each of the
four re-pairing steps. This is not double counting: Helios (Ransford et al., Sec. II.3) merges ions
into gate-zone crystals after transport and ground-state cools them (sideband cooling, ~3 ms), then
after each in-zone shift between gates applies "a small (∼300 μs) additional amount of cooling". The
2,050 µs per visit used here (Pino et al.) is, if anything, below Helios's ~3 ms. Helios also spreads
cooling over separate zones so it overlaps with gating.

## Erasure, ion loss and leakage

An optional `loss` section. Without it a file has none of these effects. No generation file sets them
yet: no rates are sourced, so they are placeholders to scan (provenance `chosen`).

```yaml
loss:
  p_erase:       {value: 0.0, unit: "", provenance: chosen, source: "..."}   # heralded erasure per qubit per
                                                                           # two-qubit gate and per round
  loss_rate:     {value: 0.0, unit: "1/s", provenance: chosen, source: "..."} # ion loss per ion per second
  t_reload:      {value: 0.0, unit: ms, provenance: chosen, source: "..."}   # replace a lost ion
  t_leak_detect: {value: 0.0, unit: us, provenance: chosen, source: "..."}   # added to the reaction time
```

`p_erase` scales every round's logical error `p_L` (with `--fits`, by the factor table simulated in
`sims/`; otherwise by the upper bound `(1 + p_erase/p_2q)^((d+1)/2)`). `loss_rate` and `t_reload` give,
after scheduling, the expected losses, a runtime range and the spare ions each tile needs; they do not
change which points are accepted. Rate units: `1/s`, `1/min`, `1/h`.

## Sources

Ransford et al., Helios, arXiv:2511.05465; Pino et al., arXiv:2003.01293 (Nature 2021); Jones & Murali,
arXiv:2510.23519; Khalid et al., arXiv:2511.10633; Fowler et al., PRA 86, 032324 (2012).
