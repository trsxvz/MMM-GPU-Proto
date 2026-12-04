Time per step (ms), GPUs, and section CDTI::integrate (ms per step, mean over the processes)

| variant | layout | runs | mean | median | smallest | largest | sd | integrate: runs | mean | median | smallest | largest | sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | soa | 4 | 5.418 | 5.412 | 5.378 | 5.469 | 0.038 |  4 | 3.361 | 3.358 | 3.339 | 3.389 | 0.023 |
| B | soa | 4 | 5.537 | 5.493 | 5.406 | 5.756 | 0.153 |  4 | 3.440 | 3.375 | 3.341 | 3.669 | 0.154 |
| C | aos | 4 | 6.174 | 6.056 | 6.029 | 6.554 | 0.254 |  4 | 3.943 | 3.919 | 3.913 | 4.019 | 0.051 |
| D | rec | 4 | 7.403 | 7.400 | 7.358 | 7.453 | 0.039 |  4 | 5.201 | 5.189 | 5.165 | 5.261 | 0.043 |
| E | aos | 4 | 6.168 | 6.148 | 5.960 | 6.417 | 0.218 |  4 | 3.897 | 3.895 | 3.865 | 3.934 | 0.030 |

Values in the order of the runs:

- A, soa: 5.469 (ev-charpy-A-round1-6157621/r3-gpu-soa-byNODES-rep1), 5.406 (ev-charpy-A-round2-6157621/r3-gpu-soa-byNODES-rep1), 5.418 (ev-charpy-A-round3-6157621/r3-gpu-soa-byNODES-rep1), 5.378 (ev-charpy-A-round4-6157621/r3-gpu-soa-byNODES-rep1)
- B, soa: 5.523 (ev-charpy-B-round1-6157621/r3-gpu-soa-byVDIM-rep1), 5.406 (ev-charpy-B-round2-6157621/r3-gpu-soa-byVDIM-rep1), 5.463 (ev-charpy-B-round3-6157621/r3-gpu-soa-byVDIM-rep1), 5.756 (ev-charpy-B-round4-6157621/r3-gpu-soa-byVDIM-rep1)
- C, aos: 6.047 (ev-charpy-C-round1-6157621/r3-gpu-aos-byVDIM-rep1), 6.029 (ev-charpy-C-round2-6157621/r3-gpu-aos-byVDIM-rep1), 6.065 (ev-charpy-C-round3-6157621/r3-gpu-aos-byVDIM-rep1), 6.554 (ev-charpy-C-round4-6157621/r3-gpu-aos-byVDIM-rep1)
- D, rec: 7.453 (ev-charpy-D-round1-6157621/r3-gpu-rec-byVDIM-rep1), 7.358 (ev-charpy-D-round2-6157621/r3-gpu-rec-byVDIM-rep1), 7.395 (ev-charpy-D-round3-6157621/r3-gpu-rec-byVDIM-rep1), 7.406 (ev-charpy-D-round4-6157621/r3-gpu-rec-byVDIM-rep1)
- E, aos: 6.417 (ev-charpy-E-round1-6157621/r3-gpu-aos-byNODES-rep1), 5.960 (ev-charpy-E-round2-6157621/r3-gpu-aos-byNODES-rep1), 6.014 (ev-charpy-E-round3-6157621/r3-gpu-aos-byNODES-rep1), 6.282 (ev-charpy-E-round4-6157621/r3-gpu-aos-byNODES-rep1)

Ratios of the means (bootstrap interval at 95 %)

| ratio | per step | interval | integrate | interval |
|---|---|---|---|---|
| D:rec / A:soa | 1.366 | 1.356 to 1.377 | 1.547 | 1.534 to 1.562 |
| D:rec / B:soa | 1.337 | 1.302 to 1.364 | 1.512 | 1.447 to 1.556 |
| B:soa / A:soa | 1.022 | 1.001 to 1.050 | 1.024 | 0.995 to 1.070 |
| C:aos / A:soa | 1.140 | 1.111 to 1.187 | 1.173 | 1.160 to 1.189 |
| E:aos / A:soa | 1.139 | 1.104 to 1.174 | 1.159 | 1.149 to 1.170 |
| D:rec / C:aos | 1.199 | 1.151 to 1.229 | 1.319 | 1.301 to 1.335 |
| C:aos / E:aos | 1.001 | 0.959 to 1.051 | 1.012 | 1.000 to 1.026 |

Kernels of the traced computations (one GPU, ms per step)

| kernel | A soa | B soa | C aos | D rec | E aos |
|---|---|---|---|---|---|
| derivatives of the unknowns | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| gradients | 1.120 | 1.120 | 1.410 | 1.570 | 1.370 |
| behaviour | 1.270 | 1.270 | 1.470 | 2.400 | 1.470 |
| inner forces | 0.860 | 0.860 | 0.850 | 0.990 | 0.840 |
| restriction (E-vector) | 0.110 | 0.110 | 0.110 | 0.110 | 0.110 |
| restriction transposed | 0.900 | 0.920 | 0.930 | 0.950 | 0.900 |
| central differences (nodes) | 0.100 | 0.110 | 0.100 | 0.100 | 0.100 |
| all the kernels | 4.590 | 4.620 | 5.110 | 6.370 | 5.030 |
