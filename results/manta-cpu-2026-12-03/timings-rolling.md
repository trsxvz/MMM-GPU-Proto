| computation | code | processes | runs | per step (ms) | smallest | largest | first step (s) | loop (s) | launch (s) | launch - loop (s) | steps | ‖u‖ | deflection (m) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| manta-same | manta | 128 | 1 | 6.091e+04 | 6.091e+04 | 6.091e+04 | 62.1 | 914.8 | 927.4 | 12.5 | 15 | 0.2138266061 |  |
| cores-same | prototype-cpu | 128 | 1 | 174.8 | 174.8 | 174.8 | 0.28 | 2.727 | 108 | 105 | 15 | 0.2138266061 |  |
| gpu | prototype-gpu | 8 | 1 | 6.853 | 6.853 | 6.853 | 0.378 | 0.474 | 16.25 | 15.8 | 15 | 0.2138266061 |  |
| manta-same-log | manta | 128 | 1 | 6.055e+04 | 6.055e+04 | 6.055e+04 | 61.2 | 909 | 921.2 | 12.2 | 15 | 0.2138266061 |  |
| cores-same-all | prototype-cpu | 192 | 1 | 120.6 | 120.6 | 120.6 | 0.213 | 1.901 | 153.7 | 152 | 15 | 0.2138266061 |  |

Ratios of the times per step (line / column):

| | manta-same | cores-same | gpu | cores-same-all |
|---|---|---|---|---|
| manta-same | 1 | 348 | 8.89e+03 | 505 |
| cores-same | 0.00287 | 1 | 25.5 | 1.45 |
| gpu | 0.000113 | 0.0392 | 1 | 0.0568 |
| cores-same-all | 0.00198 | 0.69 | 17.6 | 1 |

Time per step between two steps (ms):

| computation | runs | 5 to 15 |
|---|---|---|
| manta-same | 1 | 6.091e+04 |

Sections of the step of the prototype (ms per step, mean over the processes):

| computation | predict | setup | integrate | residual | accelerations | constraints_time | correct | update | sum |
|---|---|---|---|---|---|---|---|---|---|
| cores-same | 0.4457 | 0.9681 | 131.4 | 46.61 | 0.4479 | 0.7538 | 0.3636 | 0.5295 | 181.5 |
| gpu | 0.1341 | 0.07847 | 28.03 | 2.785 | 0.0708 | 0.3875 | 0.05107 | 0.0338 | 31.57 |
| cores-same-all | 0.2011 | 1.129 | 97.6 | 26.33 | 0.2135 | 0.3709 | 0.175 | 0.3641 | 126.4 |

Log of PETSc of manta-same-log (15 steps, loop 909.0058332 s, 60554.40379 ms per step): stages, mean over the processes, whole run

| stage | time (s) | per step (ms) |
|---|---|---|
| Main Stage | 913.4 | 6.09e+04 |
| sum | 913.4 | 6.09e+04 |

| event of PETSc (all stages) | calls | time (s) | per step (ms) |
|---|---|---|---|
| MatSolve | 30 | 24.4 | 1626 |
| MatLUFactorSym | 30 | 836.1 | 5.574e+04 |
| MatLUFactorNum | 30 | 31.25 | 2084 |
| MatAssemblyBegin | 319 | 0.1344 | 8.959 |
| MatAssemblyEnd | 319 | 0.2716 | 18.11 |
| MatMatMultSym | 30 | 0.2021 | 13.47 |
| MatMatMultNum | 30 | 0.01925 | 1.283 |
| VecAssemblyBegin | 77 | 0.2611 | 17.41 |
| VecAssemblyEnd | 77 | 0.01001 | 0.667 |
| VecScatterBegin | 285 | 0.1882 | 12.55 |
| VecScatterEnd | 285 | 0.1153 | 7.689 |
| KSPSolve | 30 | 24.8 | 1654 |
| PCSetUp | 90 | 868.8 | 5.792e+04 |
| PCApply | 30 | 24.79 | 1652 |
