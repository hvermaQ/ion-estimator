# Older hardware files

These files describe machines on published vendor roadmaps. They were the hardware files before the
rule-based generations (`gen0` to `gen6`, see [../README.md](../README.md)) replaced them. They are kept
so stored results and older tests stay readable, and they still load by name, e.g.
`--hardware qccd_2029_apollo_roadmap`. For new estimates, use the generations.

Every value carries its provenance and source inside the file; this page compares them.

## Roadmap points

All four share the same operation, transport and cooling times, measured on today's machines (the
values of generation 0), because the roadmaps claim faster operation without giving numbers.

| | 2025 measured | 2027 Sol roadmap | 2027 IonQ roadmap | 2029 Apollo roadmap |
|---|---|---|---|---|
| File | `qccd_2025_measured.yaml` | `qccd_2027_sol_roadmap.yaml` | `qccd_2027_ionq_roadmap.yaml` | `qccd_2029_apollo_roadmap.yaml` |
| Machine size `N_max` | 10⁶ (assumed large; Helios has 98) | 10⁶ (Sol roadmap: 192) | 10⁶ (roadmap: 10,000) | 10⁶ (roadmap: "thousands") |
| Zone capacity `S` | 16 (Helios batch) | 100 (assumed) | 200 (assumed) | 200 (assumed) |
| `p_2q` | 7.9×10⁻⁴ (Helios) | 2×10⁻⁴ (Sol target) | 1×10⁻⁴ (99.99% target) | 1×10⁻⁴ (Apollo target) |
| `p_1q` | 2.5×10⁻⁵ (Helios) | same | same | same |
| Decoder | FPGA fit | FPGA fit | FPGA fit | ASIC fit |

Machine size is assumed large (10⁶ ions) in every file, so it never limits a point; each file's
roadmap figure is kept in its source note. `qccd_2025_measured.yaml` holds the same values as
generation 0, and with a 16-ion zone it rejects every point for the same reason: a d = 3 patch
(17 ions) does not fit.

## Very optimistic machine (`qccd_very_optimistic.yaml`)

An upper bound, not a roadmap point. Each parameter takes the best value demonstrated anywhere, in its
own experiment, or a value 5–10× better than today's where nothing is demonstrated. These records come
from different ions, traps and groups and have never been shown together; the fast gate below had
99.8% fidelity, not 10⁻⁵.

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

One visit to the gate zone takes about 1.0–1.4 ms (d = 3–25), against 6–9 ms with today's timings.
The published cultivation figures are for p = 10⁻³ and are used unscaled here (the estimator warns),
so factory error on this file is pessimistic.

## Sources

Ransford et al., Helios, arXiv:2511.05465; Pino et al., arXiv:2003.01293 (Nature 2021); Jones & Murali,
arXiv:2510.23519; Khalid et al., arXiv:2511.10633; Quantinuum roadmap (Sol 2027, Apollo 2029) as
reported in roadmap coverage and arXiv:2509.09882; IonQ / Oxford Ionics roadmap (2025 analyst day).
