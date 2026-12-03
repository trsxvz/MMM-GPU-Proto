| computation | code | processes | runs | per step (ms) | smallest | largest | first step (s) | loop (s) | launch (s) | launch - loop (s) | steps | ‖u‖ | deflection (m) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| manta | manta | 96 | 2 | 209 | 208.4 | 209.6 | 0.573 | 208.9, 209.8 | 251.6, 253.1 | 42.7, 43.3 | 1000 | 0.001355210695 | -2.045775639e-05 |
| cores-same | prototype-cpu | 96 | 2 | 32.08 | 31.7 | 32.47 | 0.084 | 32.5, 31.77 | 167.4, 95.24 | 135, 63.5 | 1000 | 0.001355210695 | -2.045775639e-05 |
| gpu | prototype-gpu | 4 | 2 | 2.095 | 2.077 | 2.113 | 0.094 | 2.165, 2.208 | 14.19, 13.63 | 12, 11.4 | 1000 | 0.001355210695 | -2.045775639e-05 |
| manta-timed | manta | 96 | 1 | 213.4 | 213.4 | 213.4 | 0.498 | 213.7 | 256.9 | 43.2 | 1000 | 0.001355210695 | -2.045775639e-05 |
| cores-same-timed | prototype-cpu | 96 | 1 | 31.43 | 31.43 | 31.43 | 0.066 | 31.46 | 95.71 | 64.3 | 1000 | 0.001355210695 | -2.045775639e-05 |
| manta-log | manta | 96 | 1 | 215.1 | 215.1 | 215.1 | 0.452 | 215.3 | 258.9 | 43.6 | 1000 | 0.001355210695 | -2.045775639e-05 |
| cores-same-windows | prototype-cpu | 96 | 1 | 31.03 | 31.03 | 31.03 | 0.108 | 31.11 | 93.9 | 62.8 | 1000 | 0.001355210695 | -2.045775639e-05 |
| gpu-windows | prototype-gpu | 4 | 1 | 2.076 | 2.076 | 2.076 | 0.092 | 2.167 | 13.87 | 11.7 | 1000 | 0.001355210695 | -2.045775639e-05 |

Ratios of the times per step (line / column):

| | manta | cores-same | gpu |
|---|---|---|---|
| manta | 1 | 6.51 | 99.8 |
| cores-same | 0.154 | 1 | 15.3 |
| gpu | 0.01 | 0.0653 | 1 |

Time per step between two steps (ms):

| computation | runs | 50 to 300 | 400 to 1000 | 50 to 1000 |
|---|---|---|---|---|
| manta | 2 | 184.7 | 221 | 210.3 |
| cores-same-windows | 1 | 29.79 | 31.87 | 31.17 |
| gpu-windows | 1 | 1.97 | 2.142 | 2.081 |

Sections of the step of the prototype (ms per step, mean over the processes):

| computation | predict | setup | integrate | residual | accelerations | constraints_time | correct | update | sum |
|---|---|---|---|---|---|---|---|---|---|
| cores-same | 0.01741 | 0.05432 | 25.27 | 6.549 | 0.04549 | 0.09223 | 0.03429 | 0.06473 | 32.13 |
| gpu | 0.02867 | 0.01172 | 1.36 | 0.6555 | 0.02039 | 0.06461 | 0.02191 | 0.01833 | 2.181 |
| cores-same-timed | 0.01759 | 0.04437 | 24.98 | 6.189 | 0.04397 | 0.07977 | 0.03119 | 0.06556 | 31.45 |
| cores-same-windows | 0.01735 | 0.05845 | 24.51 | 6.292 | 0.04543 | 0.08457 | 0.03229 | 0.06384 | 31.1 |
| gpu-windows | 0.02874 | 0.01046 | 1.34 | 0.6552 | 0.02074 | 0.06444 | 0.02229 | 0.01874 | 2.16 |

Time spent in the behaviour (library libTimedBehaviour.so, mean over the processes):

| computation | calls per step | time per step (ms) | per call (ns) | step of this computation (ms) |
|---|---|---|---|---|
| manta-timed | 8798208 | 27.5 | 300.1 | 213.4 |
| cores-same-timed | 8798208 | 10.95 | 119.5 | 31.43 |

Log of PETSc of manta-log (1000 steps, loop 215.3288629 s, 215.0918232 ms per step): stages, mean over the processes, whole run

| stage | time (s) | per step (ms) |
|---|---|---|
| Main Stage | 254 | 254 |
| sum | 254 | 254 |

| event of PETSc (all stages) | calls | time (s) | per step (ms) |
|---|---|---|---|
| MatSolve | 671 | 2.694 | 2.694 |
| MatLUFactorSym | 671 | 6.858 | 6.858 |
| MatLUFactorNum | 671 | 3.583 | 3.583 |
| MatAssemblyBegin | 9385 | 0.2746 | 0.2746 |
| MatAssemblyEnd | 9385 | 1.753 | 1.753 |
| MatMatMultSym | 671 | 0.645 | 0.645 |
| MatMatMultNum | 671 | 0.06565 | 0.06565 |
| VecAssemblyBegin | 6006 | 7.139 | 7.139 |
| VecAssemblyEnd | 6006 | 0.2751 | 0.2751 |
| VecScatterBegin | 10039 | 0.4694 | 0.4694 |
| VecScatterEnd | 10039 | 0.1951 | 0.1951 |
| KSPSolve | 2000 | 4.155 | 4.155 |
| PCSetUp | 3342 | 14.27 | 14.27 |
| PCApply | 2000 | 3.708 | 3.708 |
