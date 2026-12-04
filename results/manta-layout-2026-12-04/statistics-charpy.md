Runs left out: mltrace-charpy-fused-round1-6157449/r3-gpu-aos-byNODES-rep1, mltrace-charpy-fused-round1-6157449/r3-gpu-soa-byNODES-rep1, mltrace-charpy-fused-round1-6157449/r3-gpu-rec-byNODES-rep1

Time per step (ms), GPUs, and section CDTI::integrate (ms per step, mean over the processes)

| variant | layout | runs | mean | median | smallest | largest | sd | integrate: runs | mean | median | smallest | largest | sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| fused | aos | 5 | 5.992 | 5.990 | 5.909 | 6.135 | 0.089 |  5 | 3.897 | 3.885 | 3.859 | 3.978 | 0.047 |
| fused | soa | 5 | 5.568 | 5.379 | 5.358 | 5.986 | 0.286 |  5 | 3.430 | 3.312 | 3.305 | 3.707 | 0.180 |
| fused | rec | 5 | 7.331 | 7.311 | 7.242 | 7.511 | 0.105 |  5 | 5.098 | 5.098 | 5.089 | 5.104 | 0.007 |

Values in the order of the runs:

- fused, aos: 5.909 (ml-charpy-fused-round1-6157403/r3-gpu-aos-byNODES-rep1), 6.135 (ml-charpy-fused-round2-6157403/r3-gpu-aos-byNODES-rep1), 6.000 (ml-charpy-fused-round3-6157403/r3-gpu-aos-byNODES-rep1), 5.925 (ml-charpy-fused-round4-6157403/r3-gpu-aos-byNODES-rep1), 5.990 (ml-charpy-fused-round5-6157403/r3-gpu-aos-byNODES-rep1)
- fused, soa: 5.358 (ml-charpy-fused-round1-6157403/r3-gpu-soa-byNODES-rep1), 5.747 (ml-charpy-fused-round2-6157403/r3-gpu-soa-byNODES-rep1), 5.379 (ml-charpy-fused-round3-6157403/r3-gpu-soa-byNODES-rep1), 5.368 (ml-charpy-fused-round4-6157403/r3-gpu-soa-byNODES-rep1), 5.986 (ml-charpy-fused-round5-6157403/r3-gpu-soa-byNODES-rep1)
- fused, rec: 7.242 (ml-charpy-fused-round1-6157403/r3-gpu-rec-byNODES-rep1), 7.273 (ml-charpy-fused-round2-6157403/r3-gpu-rec-byNODES-rep1), 7.316 (ml-charpy-fused-round3-6157403/r3-gpu-rec-byNODES-rep1), 7.511 (ml-charpy-fused-round4-6157403/r3-gpu-rec-byNODES-rep1), 7.311 (ml-charpy-fused-round5-6157403/r3-gpu-rec-byNODES-rep1)

Ratios of the means (bootstrap interval at 95 %)

| ratio | per step | interval | integrate | interval |
|---|---|---|---|---|
| fused:rec / fused:soa | 1.317 | 1.261 to 1.369 | 1.486 | 1.421 to 1.541 |
| fused:aos / fused:soa | 1.076 | 1.031 to 1.119 | 1.136 | 1.089 to 1.179 |
| fused:rec / fused:aos | 1.223 | 1.204 to 1.244 | 1.308 | 1.294 to 1.318 |

Kernels of the traced computations (one GPU, ms per step)

| kernel | fused aos | fused soa | fused rec |
|---|---|---|---|
| derivatives of the unknowns | 0.000 | 0.000 | 0.000 |
| gradients | 1.370 | 1.110 | 1.550 |
| behaviour | 1.460 | 1.250 | 2.370 |
| inner forces | 0.830 | 0.850 | 0.970 |
| restriction (E-vector) | 0.110 | 0.110 | 0.110 |
| restriction transposed | 0.900 | 0.900 | 0.920 |
| central differences (nodes) | 0.100 | 0.100 | 0.100 |
| all the kernels | 5.010 | 4.560 | 6.260 |
