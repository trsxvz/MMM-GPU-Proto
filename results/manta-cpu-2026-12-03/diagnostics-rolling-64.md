| computation | code | processes | runs | per step (ms) | smallest | largest | first step (s) | loop (s) | launch (s) | launch - loop (s) | steps | ‖u‖ | deflection (m) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| manta-same | manta | 64 | 1 | 4086 | 4086 | 4086 | 4.87 | 164.2 | 169.6 | 5.36 | 40 | 0.4067078884 |  |
| cores-same | prototype-cpu | 64 | 1 | 41.38 | 41.38 | 41.38 | 0.069 | 1.683 | 103.7 | 102 | 40 | 0.4067078884 |  |
| gpu | prototype-gpu | 4 | 1 | 2.085 | 2.085 | 2.085 | 0.085 | 0.166 | 12.2 | 12 | 40 | 0.4067078884 |  |
| manta-same-log | manta | 64 | 1 | 4070 | 4070 | 4070 | 4.38 | 163.1 | 167.6 | 4.46 | 40 | 0.4067078884 |  |
| manta-same-timed | manta | 64 | 1 | 4075 | 4075 | 4075 | 4.39 | 163.3 | 167.8 | 4.45 | 40 | 0.4067078884 |  |
| cores-same-timed | prototype-cpu | 64 | 1 | 38.47 | 38.47 | 38.47 | 0.07 | 1.57 | 43.12 | 41.5 | 40 | 0.4067078884 |  |
| manta | manta | 64 | 1 | 4069 | 4069 | 4069 | 4.45 | 163.1 | 167.6 | 4.48 | 40 | 0.4067078884 |  |
| cores-same-all | prototype-cpu | 96 | 1 | 27.68 | 27.68 | 27.68 | 0.082 | 1.161 | 64.37 | 63.2 | 40 | 0.4067078884 |  |

Ratios of the times per step (line / column):

| | manta-same | cores-same | gpu | manta | cores-same-all |
|---|---|---|---|---|---|
| manta-same | 1 | 98.7 | 1.96e+03 | 1 | 148 |
| cores-same | 0.0101 | 1 | 19.8 | 0.0102 | 1.49 |
| gpu | 0.00051 | 0.0504 | 1 | 0.000512 | 0.0753 |
| manta | 0.996 | 98.3 | 1.95e+03 | 1 | 147 |
| cores-same-all | 0.00678 | 0.669 | 13.3 | 0.0068 | 1 |

Time per step between two steps (ms):

| computation | runs | 10 to 40 |
|---|---|---|
| manta-same | 1 | 4086 |
| manta | 1 | 4070 |

Sections of the step of the prototype (ms per step, mean over the processes):

| computation | predict | setup | integrate | residual | accelerations | constraints_time | correct | update | sum |
|---|---|---|---|---|---|---|---|---|---|
| cores-same | 0.03363 | 0.1236 | 33.19 | 8.269 | 0.06457 | 0.1863 | 0.05653 | 0.09605 | 42.02 |
| gpu | 0.05973 | 0.02632 | 3.05 | 0.8059 | 0.02113 | 0.1123 | 0.02825 | 0.02667 | 4.13 |
| cores-same-timed | 0.03202 | 0.1231 | 30.68 | 7.943 | 0.06205 | 0.2083 | 0.0559 | 0.08478 | 39.19 |
| cores-same-all | 0.01612 | 0.3039 | 22.69 | 5.62 | 0.0361 | 0.1442 | 0.02873 | 0.073 | 28.91 |

Time spent in the behaviour (library libTimedBehaviour.so, mean over the processes):

| computation | calls per step | time per step (ms) | per call (ns) | step of this computation (ms) |
|---|---|---|---|---|
| manta-same-timed | 8388608 | 32 | 244.1 | 4075 |
| cores-same-timed | 8388608 | 14.47 | 110.4 | 38.47 |

Log of PETSc of manta-same-log (40 steps, loop 163.1041861 s, 4069.744275 ms per step): stages, mean over the processes, whole run

| stage | time (s) | per step (ms) |
|---|---|---|
| Main Stage | 164.1 | 4102 |
| sum | 164.1 | 4102 |

| event of PETSc (all stages) | calls | time (s) | per step (ms) |
|---|---|---|---|
| MatSolve | 80 | 1.566 | 39.16 |
| MatLUFactorSym | 80 | 148.1 | 3702 |
| MatLUFactorNum | 80 | 2.874 | 71.84 |
| MatAssemblyBegin | 844 | 0.05137 | 1.284 |
| MatAssemblyEnd | 844 | 0.1804 | 4.51 |
| MatMatMultSym | 80 | 0.1402 | 3.506 |
| MatMatMultNum | 80 | 0.01217 | 0.3044 |
| VecAssemblyBegin | 202 | 0.4127 | 10.32 |
| VecAssemblyEnd | 202 | 0.01206 | 0.3015 |
| VecScatterBegin | 760 | 0.1028 | 2.571 |
| VecScatterEnd | 760 | 0.06772 | 1.693 |
| KSPSolve | 80 | 1.723 | 43.06 |
| PCSetUp | 240 | 151.7 | 3791 |
| PCApply | 80 | 1.717 | 42.94 |
