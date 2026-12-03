# Fits from the simulations

Written by `sims/summarize_fits.py`. Assumed today: `A` = 0.03, `p_th` = 0.01, `α_th` = 1/6, idle weight 1.
Decode times are software on one core of this machine; `matching` is `pymatching` for one patch and
`ordered` for patches joined by CNOTs. Empty cells: not fitted yet.

| noise | decoder | A | p_th | α_th | idle weight c | CNOT step: 2 rounds / 1 | decode, d = 5 (µs/round) | β |
|---|---|---|---|---|---|---|---|---|
| uniform | matching | 0.03895 ± 0.0012 | 0.0115 ± 0.00011 | 0.4024 ± 0.013 |  | 1.225 |  |  |
| gen0 | matching | 0.03831 ± 0.0011 | 0.01157 ± 9.9e-05 | 0.3933 ± 0.012 | 0.2558 ± 0.013 | 1.249 | 0.03333 / 0.3825 | 1.177 / 1.209 |
| gen1 | matching | 0.03767 ± 0.0011 | 0.01149 ± 0.0001 | 0.3973 ± 0.014 | 0.2553 ± 0.016 | 1.249 | 0.02009 / 0.3539 | 1.096 / 1.18 |
| gen2 | matching | 0.03898 ± 0.001 | 0.01156 ± 9.2e-05 | 0.3934 ± 0.015 | 0.2459 ± 0.012 | 1.255 | 0.01385 / 0.3352 | 1.011 / 1.176 |
| gen3 | matching | 0.03767 ± 0.0011 | 0.01142 ± 0.0001 | 0.3917 ± 0.012 | 0.2555 ± 0.013 | 1.262 | 0.01071 / 0.3213 | 0.9604 / 1.175 |
| gen4 | matching | 0.03902 ± 0.0011 | 0.01151 ± 9.8e-05 | 0.3926 ± 0.012 | 0.2518 ± 0.0091 | 1.266 | 0.009663 / 0.3213 | 0.9084 / 1.175 |
| gen5 | matching | 0.03866 ± 0.001 | 0.01146 ± 8.9e-05 | 0.393 ± 0.011 | 0.2516 ± 0.013 | 1.244 | 0.00888 / 0.3198 | 0.9148 / 1.173 |
| gen6 | matching | 0.0387 ± 0.00098 | 0.01142 ± 8.7e-05 | 0.3876 ± 0.012 | 0.2534 ± 0.01 | 1.268 | 0.008514 / 0.3202 | 0.8897 / 1.168 |

Assumed today: window k = 3, two patches decoded together, c_inj = 1, a Y operation worth
floor(d/2) + 2 rounds of memory (4 at d = 5).

| noise | decoder | window k | line: pairs / together | c_inj corner | c_inj Li | c_inj hook | Y operation, d = 5 (rounds) | cultivation attempts | cultivation error (stage 1) |
|---|---|---|---|---|---|---|---|---|---|
| uniform | matching | 3 | 96.25 | 2.964 | 4.679 | 2.009 | 8.022 |  |  |
| gen0 | matching | 3 | 91.43 | 2.355 | 2.788 | 0.6592 | 8.152 | 1.1 | 4.658e-09 |
| gen1 | matching | 3 | 90.94 | 2.353 | 2.804 | 0.6603 | 8.132 | 1.049 | 6.138e-10 |
| gen2 | matching | 3 | 94.5 | 2.354 | 2.808 | 0.6733 | 7.759 | 1.024 | 8.345e-11 |
| gen3 | matching | 3 | 88.29 | 2.366 | 2.826 | 0.67 | 8.362 | 1.012 | 1.039e-11 |
| gen4 | matching | 3 | 89.92 | 2.376 | 2.782 | 0.6835 | 8.208 | 1.006 | 1.334e-12 |
| gen5 | matching | 3 | 92.53 | 2.385 | 2.819 | 0.6705 | 8.063 | 1.003 | 1.699e-13 |
| gen6 | matching | 3 | 88.9 | 2.393 | 2.819 | 0.6838 | 8.276 | 1.002 | 2.308e-14 |

15-to-1 fault counting (any noise): `c_out` = 0.75 (bound 16), `c_rej` = 10.75 (bound 0).
