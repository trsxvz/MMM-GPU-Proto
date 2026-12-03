Time per step (ms), GPUs, and section CDTI::integrate (ms per step, mean over the processes)

| variant | layout | runs | mean | median | smallest | largest | sd | integrate: runs | mean | median | smallest | largest | sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| base | aos | 5 | 8.241 | 8.240 | 8.200 | 8.285 | 0.032 |  5 | 5.898 | 5.894 | 5.875 | 5.926 | 0.019 |
| base | soa | 5 | 6.309 | 6.290 | 6.199 | 6.498 | 0.113 |  5 | 4.065 | 4.040 | 3.990 | 4.209 | 0.084 |
| deriv | aos | 5 | 6.841 | 6.842 | 6.803 | 6.890 | 0.035 |  5 | 4.514 | 4.521 | 4.471 | 4.558 | 0.032 |
| fused | aos | 5 | 6.427 | 6.415 | 6.372 | 6.488 | 0.056 |  5 | 4.127 | 4.138 | 4.055 | 4.193 | 0.051 |
| fused | soa | 5 | 5.809 | 5.809 | 5.772 | 5.843 | 0.025 |  5 | 3.559 | 3.559 | 3.526 | 3.589 | 0.023 |
| scratch | aos | 5 | 6.782 | 6.790 | 6.732 | 6.837 | 0.043 |  5 | 4.462 | 4.455 | 4.439 | 4.493 | 0.025 |

Values in the order of the runs:

- base, aos: 8.200 (lf-rolling-base-round1-6156792/r3-gpu-aos-byNODES-rep1), 8.256 (lf-rolling-base-round2-6156792/r3-gpu-aos-byNODES-rep1), 8.285 (lf-rolling-base-round3-6156792/r3-gpu-aos-byNODES-rep1), 8.222 (lf-rolling-base-round4-6156792/r3-gpu-aos-byNODES-rep1), 8.240 (lf-rolling-base-round5-6156792/r3-gpu-aos-byNODES-rep1)
- base, soa: 6.290 (lf-rolling-base-round1-6156792/r3-gpu-soa-byNODES-rep1), 6.498 (lf-rolling-base-round2-6156792/r3-gpu-soa-byNODES-rep1), 6.304 (lf-rolling-base-round3-6156792/r3-gpu-soa-byNODES-rep1), 6.199 (lf-rolling-base-round4-6156792/r3-gpu-soa-byNODES-rep1), 6.255 (lf-rolling-base-round5-6156792/r3-gpu-soa-byNODES-rep1)
- deriv, aos: 6.890 (lf-rolling-deriv-round1-6156792/r3-gpu-aos-byNODES-rep1), 6.842 (lf-rolling-deriv-round2-6156792/r3-gpu-aos-byNODES-rep1), 6.859 (lf-rolling-deriv-round3-6156792/r3-gpu-aos-byNODES-rep1), 6.813 (lf-rolling-deriv-round4-6156792/r3-gpu-aos-byNODES-rep1), 6.803 (lf-rolling-deriv-round5-6156792/r3-gpu-aos-byNODES-rep1)
- fused, aos: 6.488 (lf-rolling-fused-round1-6156792/r3-gpu-aos-byNODES-rep1), 6.415 (lf-rolling-fused-round2-6156792/r3-gpu-aos-byNODES-rep1), 6.372 (lf-rolling-fused-round3-6156792/r3-gpu-aos-byNODES-rep1), 6.377 (lf-rolling-fused-round4-6156792/r3-gpu-aos-byNODES-rep1), 6.484 (lf-rolling-fused-round5-6156792/r3-gpu-aos-byNODES-rep1)
- fused, soa: 5.808 (lf-rolling-fused-round1-6156792/r3-gpu-soa-byNODES-rep1), 5.810 (lf-rolling-fused-round2-6156792/r3-gpu-soa-byNODES-rep1), 5.809 (lf-rolling-fused-round3-6156792/r3-gpu-soa-byNODES-rep1), 5.843 (lf-rolling-fused-round4-6156792/r3-gpu-soa-byNODES-rep1), 5.772 (lf-rolling-fused-round5-6156792/r3-gpu-soa-byNODES-rep1)
- scratch, aos: 6.790 (lf-rolling-scratch-round1-6156792/r3-gpu-aos-byNODES-rep1), 6.804 (lf-rolling-scratch-round2-6156792/r3-gpu-aos-byNODES-rep1), 6.732 (lf-rolling-scratch-round3-6156792/r3-gpu-aos-byNODES-rep1), 6.747 (lf-rolling-scratch-round4-6156792/r3-gpu-aos-byNODES-rep1), 6.837 (lf-rolling-scratch-round5-6156792/r3-gpu-aos-byNODES-rep1)

Ratios of the means (bootstrap interval at 95 %)

| ratio | per step | interval | integrate | interval |
|---|---|---|---|---|
| base:aos / base:soa | 1.306 | 1.286 to 1.322 | 1.451 | 1.425 to 1.470 |
| deriv:aos / base:soa | 1.084 | 1.068 to 1.098 | 1.111 | 1.090 to 1.127 |
| scratch:aos / base:soa | 1.075 | 1.058 to 1.089 | 1.098 | 1.078 to 1.113 |
| fused:aos / fused:soa | 1.106 | 1.098 to 1.115 | 1.160 | 1.147 to 1.172 |
| fused:aos / base:soa | 1.019 | 1.002 to 1.033 | 1.015 | 0.995 to 1.033 |
| deriv:aos / base:aos | 0.830 | 0.826 to 0.834 | 0.765 | 0.761 to 0.770 |
| scratch:aos / base:aos | 0.823 | 0.818 to 0.828 | 0.757 | 0.753 to 0.760 |
| fused:aos / base:aos | 0.780 | 0.774 to 0.786 | 0.700 | 0.693 to 0.707 |
| fused:soa / base:soa | 0.921 | 0.906 to 0.932 | 0.875 | 0.860 to 0.888 |
| scratch:aos / deriv:aos | 0.991 | 0.985 to 0.998 | 0.988 | 0.982 to 0.996 |
| fused:aos / scratch:aos | 0.948 | 0.940 to 0.956 | 0.925 | 0.915 to 0.934 |

Kernels of the traced computations (one GPU, ms per step)

| kernel | base aos | base soa | deriv aos | fused aos | fused soa | scratch aos |
|---|---|---|---|---|---|---|
| derivatives of the unknowns | 2.180 | 0.930 | 0.910 | 0.000 | 0.000 | 0.910 |
| gradients | 0.990 | 0.690 | 0.960 | 1.490 | 1.160 | 0.960 |
| behaviour | 1.640 | 1.370 | 1.640 | 1.640 | 1.390 | 1.670 |
| inner forces | 0.820 | 0.820 | 0.830 | 0.820 | 0.830 | 0.840 |
| restriction (E-vector) | 0.120 | 0.120 | 0.120 | 0.120 | 0.120 | 0.130 |
| restriction transposed | 1.060 | 0.980 | 1.020 | 0.940 | 0.950 | 1.020 |
| all the kernels | 7.210 | 5.290 | 5.860 | 5.370 | 4.830 | 5.910 |
