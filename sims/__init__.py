"""Offline Stim simulations for the ion estimator (v1.5, design decisions 65 and 68).

The estimator never imports this package. Simulations import the estimator's round and hardware model,
run offline in the environment `.venv-sims` (outermost directory), and write fit files.
"""
