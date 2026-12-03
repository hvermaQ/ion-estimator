# Glossary

## Terms

| Term | Meaning |
|---|---|
| Patch | One logical qubit in the rotated surface code: `d²` data + `d² − 1` ancilla ions |
| Zone | Region where gates and measurements happen; holds up to `S` ions |
| Shelf | Storage region a zone serves; patches wait there and pick up idle error |
| Visit | One trip: load, gate, measure, reset, unload. A unit of time |
| Sweep | Enough visits for every live patch to get one QEC round |
| Live patch | A patch holding quantum information: data, a helper state in stock, or a patch of the phase a factory is running |
| Round | One measurement of all of a patch's stabilizers: `2·t_1q + 4·t_layer` plus readout |
| Layer | One step of gates running at the same time |
| Helper patch | A patch holding a magic state (for T) or Y state (for S), consumed by a gadget |
| Gadget | Helper patch + transversal CNOT + helper readout (+ T's conditional S) |
| Transversal gate | A gate applied qubit by qubit across patches (or within one), so one fault causes at most one error per patch |
| Pauli frame | Two classical bits per patch recording pending Pauli corrections; never applied as gates |
| Detection event | A stabilizer whose value changed between rounds |
| Correlated decoding | Decoding patches that shared a transversal gate together, before and after the gate |
| Reaction time | Time from measurement to a decoded result that a later gate depends on |
| Cultivation | Growing a magic state in a small code, checking it and discarding failures |
| Distillation | Producing a better magic state from several worse ones (e.g. 15-to-1) |
| Rotated / unrotated surface code | Same distance; rotated uses `2d² − 1` ions, unrotated `(2d − 1)²` |
| Hook error | An ancilla fault spreading to two data qubits; contained by the gate order within a check |
| Pareto frontier | Points where nothing else has both fewer qubits and a shorter runtime |
| Provenance | Where a number comes from: measured, chosen or computed |

## Symbols

### Code and scan

| Symbol | Meaning |
|---|---|
| `d` | Code distance (scan variable) |
| `F_T`, `F_Y` | Number of magic-state and Y-state supply units (scan variables; with `roadmap.yaml`, `F_T` is the chip's total and `F_Y` counts per data tile) |
| `P_syn` | Synthesis total, `N_R · ε_syn` (scan variable for circuits with rotations) |
| `N` | Number of live patches (in timing formulas) or decoding-graph nodes (in the decoder formula) |
| `A`, `p_th` | Prefactor and threshold of the logical error formula |

### Hardware

| Symbol | Meaning |
|---|---|
| `N_max` | Machine size, physical qubits |
| `S` | Zone capacity, ions |
| `p_1q`, `p_2q` | Single- and two-qubit gate errors |
| `p_inject` | Error of a raw injected magic state, `c_inj · p_2q` (decision 51b) |
| `t_1q`, `t_2q` | Single-qubit layer time, two-qubit gate time |
| `t_reposition` | Moving ions into the next layer's pairs inside the zone |
| `t_layer` | `t_2q + t_reposition` |
| `t_load(d, N)` | Moving a visit's patches between shelf and zone |
| `t_hop`, `t_split`, `t_merge`, `t_junction_in`, `t_junction_out` | Transport primitives |
| `t_cool` | Recooling after transport |
| `t_measure`, `t_reset` | Readout and reset times |
| `T2` | Coherence time of a stored ion |
| `α_dec`, `β_dec` | Decoder timing fit, `t_decode = α_dec · N^β_dec` per round |
| `t_comm`, `t_compute` | Decoder round trip and classical processing |

### Derived times

| Symbol | Meaning |
|---|---|
| `t_visit` | One visit: `t_load + t_cool + layer time + t_measure + t_reset` |
| `t_sweep` | Sum of visit times in one sweep; time between a patch's rounds |
| `t_reaction` | `t_comm + t_compute + window · t_decode` |
| `t_T` | Wait before a blocking gate after a T gadget: `t_visit + (k−1)·t_sweep + t_reaction` (+ S, half the time) |

### Model choices

| Symbol | Meaning | Default |
|---|---|---|
| `ε` | Total error budget | set per run |
| `ε_syn` | Error allowed per rotation synthesis, `P_syn / N_R` | `P_syn` is scanned |
| `rounds_per_CNOT` | Rounds after a transversal CNOT | 1 |
| `n_buf` | Buffer rounds before a helper's readout | 1 |
| `k` | Rounds of the data patch decoded per T gadget | 3 |
| `α_th` | Threshold penalty per CNOT in a round | 1/6 |
| `τ*` | v1.6, `round_interval: tuned`: an idle patch skips rounds while the time since its last round is below `τ*` (decision 71) | every sweep |
| `ratio(g)` | v1.6, simulated: a round's error after a gap `g` over a back-to-back round's (experiment 11) | – |

### Error terms

| Symbol | Meaning |
|---|---|
| `p_eff` | `p_2q + idle / T2`, per patch per round |
| `p_th,eff` | `p_th / (1 + α_th · x)`, `x` = CNOTs in the round |
| `p_L` | `A · (p_eff / p_th,eff)^((d+1)/2)`, per patch per round |
| `P_mem`, `P_T`, `P_Y`, `P_syn` | Failure contributions: memory, magic states, Y states, synthesis |
| `P_fail` | Their sum; a point is accepted if `P_mem + P_T + P_Y ≤ ε − P_syn` |
| `N_T`, `N_S`, `N_R` | Numbers of T gadgets, S gates (incl. expected T corrections), rotations |
| `e_in` | Error of a distillation input |
| `idle` | A patch's time from the end of its last round to the start of its current visit |
| `e(state)` | A helper state's running error: what its factory left, plus its waiting and consumption rounds, booked at consumption |
| Phase | A period in which a factory does one thing with one size of patch (patches, distance, rounds, check, error rule) |
| `c_out`, `c_rej` | Per-round weights of patch errors on a distillation run's output and rejection (bound 16 and 0) |
| Lead time | Time for a factory to make one state (mean for random-attempt factories) |
| `m` | Zone size as patches per visit (no longer scanned, decision 58) |
| Design | One entry of the factory catalogue: cultivation, 15-to-1, shrink-and-measure, hybrid, two or three levels |
| Blueprint | The machine a frontier point needs: zone, tiles, factory design and count, Y units, d (v1.4: plus generation, placement, `n_F`) |
| `c_inj` | Injected T-state error per unit `p_2q`: `p_inject = c_inj · p_2q` (decision 51b) |
| Generation | One hardware file of the rule-based roadmap, 0 (today's measured machine) to 6 (v1.4, decisions 52-56) |
| `c` | Crystal size: qubit ions moved together through a junction (one value per generation in v1.4) |
| Placement | Where factories sit: *distributed* (in every tile) or *centralized* (on `n_F` central tiles), scanned in v1.4 (decision 57) |
| `n_F` | Number of central factory tiles, centralized placement only |
| Peak qubits | Most qubit ions holding live patches at once over the run: the headline qubit number |
| Average qubits | Live qubit ions weighted by time; × runtime = qubit-seconds (reported, not optimized; v1.4) |
| Chip size | Trap places, in ions: zone places × `G` + storage slots × ions per patch (reported, not optimized; v1.4) |
| Qubit profile | Live ions over time, split into data, T factories, Y units and stock (finished magic and Y states waiting), kept for frontier points (v1.4) |
| Floors | Qubits and runtime a point cannot go below, known before scheduling; used to skip points (decision 60) |
