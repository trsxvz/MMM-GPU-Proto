Time per step (ms), GPUs, and section CDTI::integrate (ms per step, mean over the processes)

| variant | layout | runs | mean | median | smallest | largest | sd | integrate: runs | mean | median | smallest | largest | sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | soa | 4 | 5.836 | 5.850 | 5.738 | 5.906 | 0.073 |  4 | 3.634 | 3.640 | 3.560 | 3.696 | 0.058 |
| B | soa | 4 | 5.791 | 5.793 | 5.751 | 5.827 | 0.035 |  4 | 3.579 | 3.584 | 3.551 | 3.595 | 0.021 |
| C | aos | 4 | 6.660 | 6.469 | 6.379 | 7.323 | 0.444 |  4 | 4.303 | 4.187 | 4.148 | 4.692 | 0.260 |
| D | rec | 4 | 7.624 | 7.613 | 7.574 | 7.696 | 0.055 |  4 | 5.250 | 5.240 | 5.231 | 5.290 | 0.027 |
| E | aos | 4 | 6.481 | 6.383 | 6.324 | 6.834 | 0.238 |  4 | 4.199 | 4.174 | 4.116 | 4.332 | 0.095 |

Values in the order of the runs:

- A, soa: 5.873 (ev-rolling-A-round1-6157622/r3-gpu-soa-byNODES-rep1), 5.738 (ev-rolling-A-round2-6157622/r3-gpu-soa-byNODES-rep1), 5.906 (ev-rolling-A-round3-6157622/r3-gpu-soa-byNODES-rep1), 5.827 (ev-rolling-A-round4-6157622/r3-gpu-soa-byNODES-rep1)
- B, soa: 5.773 (ev-rolling-B-round1-6157622/r3-gpu-soa-byVDIM-rep1), 5.813 (ev-rolling-B-round2-6157622/r3-gpu-soa-byVDIM-rep1), 5.827 (ev-rolling-B-round3-6157622/r3-gpu-soa-byVDIM-rep1), 5.751 (ev-rolling-B-round4-6157622/r3-gpu-soa-byVDIM-rep1)
- C, aos: 6.451 (ev-rolling-C-round1-6157622/r3-gpu-aos-byVDIM-rep1), 7.323 (ev-rolling-C-round2-6157622/r3-gpu-aos-byVDIM-rep1), 6.379 (ev-rolling-C-round3-6157622/r3-gpu-aos-byVDIM-rep1), 6.486 (ev-rolling-C-round4-6157622/r3-gpu-aos-byVDIM-rep1)
- D, rec: 7.589 (ev-rolling-D-round1-6157622/r3-gpu-rec-byVDIM-rep1), 7.574 (ev-rolling-D-round2-6157622/r3-gpu-rec-byVDIM-rep1), 7.696 (ev-rolling-D-round3-6157622/r3-gpu-rec-byVDIM-rep1), 7.637 (ev-rolling-D-round4-6157622/r3-gpu-rec-byVDIM-rep1)
- E, aos: 6.834 (ev-rolling-E-round1-6157622/r3-gpu-aos-byNODES-rep1), 6.412 (ev-rolling-E-round2-6157622/r3-gpu-aos-byNODES-rep1), 6.324 (ev-rolling-E-round3-6157622/r3-gpu-aos-byNODES-rep1), 6.354 (ev-rolling-E-round4-6157622/r3-gpu-aos-byNODES-rep1)

Ratios of the means (bootstrap interval at 95 %)

| ratio | per step | interval | integrate | interval |
|---|---|---|---|---|
| D:rec / A:soa | 1.306 | 1.291 to 1.323 | 1.445 | 1.425 to 1.466 |
| D:rec / B:soa | 1.317 | 1.307 to 1.327 | 1.467 | 1.458 to 1.477 |
| B:soa / A:soa | 0.992 | 0.981 to 1.005 | 0.985 | 0.971 to 1.000 |
| C:aos / A:soa | 1.141 | 1.094 to 1.217 | 1.184 | 1.137 to 1.256 |
| E:aos / A:soa | 1.111 | 1.081 to 1.151 | 1.156 | 1.130 to 1.184 |
| D:rec / C:aos | 1.145 | 1.073 to 1.192 | 1.220 | 1.150 to 1.264 |
| C:aos / E:aos | 1.028 | 0.971 to 1.097 | 1.025 | 0.980 to 1.088 |

Kernels of the traced computations (one GPU, ms per step)

| kernel | A soa | B soa | C aos | D rec | E aos |
|---|---|---|---|---|---|
| derivatives of the unknowns | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| gradients | 1.140 | 1.140 | 1.500 | 1.590 | 1.480 |
| behaviour | 1.380 | 1.390 | 1.610 | 2.390 | 1.630 |
| inner forces | 0.820 | 0.810 | 0.810 | 1.000 | 0.810 |
| restriction (E-vector) | 0.120 | 0.120 | 0.120 | 0.120 | 0.120 |
| restriction transposed | 0.900 | 0.910 | 0.920 | 0.970 | 0.900 |
| central differences (nodes) | 0.120 | 0.110 | 0.120 | 0.130 | 0.110 |
| all the kernels | 4.720 | 4.710 | 5.320 | 6.450 | 5.290 |
