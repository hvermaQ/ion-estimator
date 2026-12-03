# Design documentation

ion-estimator is a resource estimator for fault-tolerant circuits on trapped-ion (QCCD) hardware.
Given a logical circuit and a hardware description, it reports how many physical qubits and how much
time the circuit needs, and what limits it.

Instead of closed-form timings, it **schedules** the work. Patches of qubits are moved into a gate
zone, gated, checked and moved out. The runtime, the error and the bottlenecks all come out of that
schedule.

These documents describe the design. Numbered decisions ("decision 11") refer to the project's design
log, which records the reason behind each choice. The log is not part of this repository; the
documents state the choices themselves, and the numbers only tie them to the log.

## Reading order

| File | What it covers |
|---|---|
| [architecture.md](architecture.md) | The machine model: zones, patches, shelves, visits, sweeps. Start here. |
| [logical_operations.md](logical_operations.md) | How each logical gate (CNOT, H, S, T, measurement, ...) runs and what it costs |
| [hardware.md](hardware.md) | Every hardware parameter, the timing formulas, and the hardware config file |
| [factories.md](factories.md) | Magic-state and Y-state supply |
| [decoder.md](decoder.md) | Reaction time and decoder throughput |
| [error_model.md](error_model.md) | How the total failure probability is calculated |
| [scheduler.md](scheduler.md) | How the schedule is built, and what it records |
| [inputs_outputs.md](inputs_outputs.md) | The inputs, the scan, the rejection rules and every output |
| [simulation_plan.md](simulation_plan.md) | The Stim experiments and how their fits feed the estimator |
| [testing.md](testing.md) | The test levels and how to run each |
| [roadmap.md](roadmap.md) | The versions and what each one added |
| [glossary.md](glossary.md) | Every symbol and term, in one table |
| [implementation_notes.md](implementation_notes.md) | Choices the code makes beyond these documents |

## Standing rule

Fix one architecture and stay parametric inside it. The architecture is: trapped ions, the rotated
surface code, transversal logical gates, and patches that visit a gate zone. Everything else is a
parameter. New ideas arrive as parameters of this architecture, not as alternative compute models.

## Where to find things

- Running the estimator: [../README.md](../README.md).
- Hardware generations and the sources of each value: [../configs/hardware/README.md](../src/ion_estimator/configs/hardware/README.md).
- The simulations and their fits: [../sims/README.md](../sims/README.md).
- Batch runs: [../runs/README.md](../runs/README.md).
