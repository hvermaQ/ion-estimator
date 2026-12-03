"""Parametric resource estimator for fault-tolerant circuits on trapped-ion (QCCD) hardware.

The estimator schedules the work instead of using closed-form timings: surface-code patches are
moved into a gate zone, gated, checked and moved out, and runtime, error and bottlenecks all come out
of that schedule. Design documentation: ``docs/`` in this folder.
"""

__version__ = "1.9.0"
