Time per step (ms), GPUs, and section CDTI::integrate (ms per step, mean over the processes)

| variant | layout | runs | mean | median | smallest | largest | sd | integrate: runs | mean | median | smallest | largest | sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| fused | aos | 5 | 6.522 | 6.391 | 6.380 | 7.050 | 0.295 |  5 | 4.164 | 4.120 | 4.093 | 4.345 | 0.103 |
| fused | soa | 5 | 5.996 | 5.850 | 5.750 | 6.625 | 0.362 |  5 | 3.643 | 3.561 | 3.545 | 3.953 | 0.175 |
| fused | rec | 5 | 7.571 | 7.538 | 7.515 | 7.734 | 0.092 |  5 | 5.187 | 5.190 | 5.155 | 5.233 | 0.032 |

Values in the order of the runs:

- fused, aos: 6.386 (ml-rolling-fused-round1-6157404/r3-gpu-aos-byNODES-rep1), 6.404 (ml-rolling-fused-round2-6157404/r3-gpu-aos-byNODES-rep1), 6.391 (ml-rolling-fused-round3-6157404/r3-gpu-aos-byNODES-rep1), 6.380 (ml-rolling-fused-round4-6157404/r3-gpu-aos-byNODES-rep1), 7.050 (ml-rolling-fused-round5-6157404/r3-gpu-aos-byNODES-rep1)
- fused, soa: 5.750 (ml-rolling-fused-round1-6157404/r3-gpu-soa-byNODES-rep1), 5.982 (ml-rolling-fused-round2-6157404/r3-gpu-soa-byNODES-rep1), 5.850 (ml-rolling-fused-round3-6157404/r3-gpu-soa-byNODES-rep1), 6.625 (ml-rolling-fused-round4-6157404/r3-gpu-soa-byNODES-rep1), 5.776 (ml-rolling-fused-round5-6157404/r3-gpu-soa-byNODES-rep1)
- fused, rec: 7.734 (ml-rolling-fused-round1-6157404/r3-gpu-rec-byNODES-rep1), 7.520 (ml-rolling-fused-round2-6157404/r3-gpu-rec-byNODES-rep1), 7.538 (ml-rolling-fused-round3-6157404/r3-gpu-rec-byNODES-rep1), 7.515 (ml-rolling-fused-round4-6157404/r3-gpu-rec-byNODES-rep1), 7.548 (ml-rolling-fused-round5-6157404/r3-gpu-rec-byNODES-rep1)

Ratios of the means (bootstrap interval at 95 %)

| ratio | per step | interval | integrate | interval |
|---|---|---|---|---|
| fused:rec / fused:soa | 1.263 | 1.197 to 1.312 | 1.424 | 1.365 to 1.463 |
| fused:aos / fused:soa | 1.088 | 1.028 to 1.151 | 1.143 | 1.093 to 1.186 |
| fused:rec / fused:aos | 1.161 | 1.115 to 1.193 | 1.246 | 1.218 to 1.265 |

Kernels of the traced computations (one GPU, ms per step)

| kernel | fused aos | fused soa | fused rec |
|---|---|---|---|
| derivatives of the unknowns | 0.000 | 0.000 | 0.000 |
| gradients | 1.450 | 1.160 | 1.590 |
| behaviour | 1.580 | 1.370 | 2.330 |
| inner forces | 0.810 | 0.820 | 1.030 |
| restriction (E-vector) | 0.120 | 0.120 | 0.120 |
| restriction transposed | 0.970 | 0.960 | 0.950 |
| central differences (nodes) | 0.140 | 0.140 | 0.140 |
| all the kernels | 5.310 | 4.810 | 6.420 |
