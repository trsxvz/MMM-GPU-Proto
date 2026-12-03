Time per step (ms), GPUs, and section CDTI::integrate (ms per step, mean over the processes)

| variant | layout | runs | mean | median | smallest | largest | sd | integrate: runs | mean | median | smallest | largest | sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| base | aos | 5 | 7.891 | 7.730 | 7.656 | 8.588 | 0.392 |  5 | 5.722 | 5.622 | 5.583 | 6.140 | 0.235 |
| base | soa | 5 | 5.832 | 5.833 | 5.777 | 5.878 | 0.037 |  5 | 3.814 | 3.810 | 3.786 | 3.843 | 0.022 |
| deriv | aos | 5 | 6.399 | 6.394 | 6.336 | 6.514 | 0.071 |  5 | 4.299 | 4.295 | 4.275 | 4.335 | 0.024 |
| fused | aos | 5 | 5.985 | 5.952 | 5.902 | 6.176 | 0.109 |  5 | 3.911 | 3.881 | 3.860 | 4.051 | 0.079 |
| fused | soa | 5 | 5.551 | 5.439 | 5.377 | 6.098 | 0.308 |  5 | 3.408 | 3.362 | 3.312 | 3.630 | 0.131 |
| scratch | aos | 5 | 6.385 | 6.302 | 6.245 | 6.704 | 0.185 |  5 | 4.308 | 4.246 | 4.223 | 4.525 | 0.126 |

Values in the order of the runs:

- base, aos: 7.713 (lf-charpy-base-round1-6156791/r3-gpu-aos-byNODES-rep1), 8.588 (lf-charpy-base-round2-6156791/r3-gpu-aos-byNODES-rep1), 7.766 (lf-charpy-base-round3-6156791/r3-gpu-aos-byNODES-rep1), 7.730 (lf-charpy-base-round4-6156791/r3-gpu-aos-byNODES-rep1), 7.656 (lf-charpy-base-round5-6156791/r3-gpu-aos-byNODES-rep1)
- base, soa: 5.850 (lf-charpy-base-round1-6156791/r3-gpu-soa-byNODES-rep1), 5.777 (lf-charpy-base-round2-6156791/r3-gpu-soa-byNODES-rep1), 5.821 (lf-charpy-base-round3-6156791/r3-gpu-soa-byNODES-rep1), 5.833 (lf-charpy-base-round4-6156791/r3-gpu-soa-byNODES-rep1), 5.878 (lf-charpy-base-round5-6156791/r3-gpu-soa-byNODES-rep1)
- deriv, aos: 6.409 (lf-charpy-deriv-round1-6156791/r3-gpu-aos-byNODES-rep1), 6.336 (lf-charpy-deriv-round2-6156791/r3-gpu-aos-byNODES-rep1), 6.394 (lf-charpy-deriv-round3-6156791/r3-gpu-aos-byNODES-rep1), 6.514 (lf-charpy-deriv-round4-6156791/r3-gpu-aos-byNODES-rep1), 6.345 (lf-charpy-deriv-round5-6156791/r3-gpu-aos-byNODES-rep1)
- fused, aos: 5.902 (lf-charpy-fused-round1-6156791/r3-gpu-aos-byNODES-rep1), 5.957 (lf-charpy-fused-round2-6156791/r3-gpu-aos-byNODES-rep1), 6.176 (lf-charpy-fused-round3-6156791/r3-gpu-aos-byNODES-rep1), 5.952 (lf-charpy-fused-round4-6156791/r3-gpu-aos-byNODES-rep1), 5.937 (lf-charpy-fused-round5-6156791/r3-gpu-aos-byNODES-rep1)
- fused, soa: 5.455 (lf-charpy-fused-round1-6156791/r3-gpu-soa-byNODES-rep1), 5.439 (lf-charpy-fused-round2-6156791/r3-gpu-soa-byNODES-rep1), 6.098 (lf-charpy-fused-round3-6156791/r3-gpu-soa-byNODES-rep1), 5.377 (lf-charpy-fused-round4-6156791/r3-gpu-soa-byNODES-rep1), 5.384 (lf-charpy-fused-round5-6156791/r3-gpu-soa-byNODES-rep1)
- scratch, aos: 6.245 (lf-charpy-scratch-round1-6156791/r3-gpu-aos-byNODES-rep1), 6.386 (lf-charpy-scratch-round2-6156791/r3-gpu-aos-byNODES-rep1), 6.289 (lf-charpy-scratch-round3-6156791/r3-gpu-aos-byNODES-rep1), 6.302 (lf-charpy-scratch-round4-6156791/r3-gpu-aos-byNODES-rep1), 6.704 (lf-charpy-scratch-round5-6156791/r3-gpu-aos-byNODES-rep1)

Ratios of the means (bootstrap interval at 95 %)

| ratio | per step | interval | integrate | interval |
|---|---|---|---|---|
| base:aos / base:soa | 1.353 | 1.317 to 1.414 | 1.500 | 1.466 to 1.556 |
| deriv:aos / base:soa | 1.097 | 1.087 to 1.109 | 1.127 | 1.120 to 1.134 |
| scratch:aos / base:soa | 1.095 | 1.074 to 1.123 | 1.130 | 1.109 to 1.159 |
| fused:aos / fused:soa | 1.078 | 1.025 to 1.119 | 1.148 | 1.107 to 1.184 |
| fused:aos / base:soa | 1.026 | 1.014 to 1.044 | 1.025 | 1.012 to 1.045 |
| deriv:aos / base:aos | 0.811 | 0.776 to 0.835 | 0.751 | 0.724 to 0.769 |
| scratch:aos / base:aos | 0.809 | 0.772 to 0.842 | 0.753 | 0.724 to 0.781 |
| fused:aos / base:aos | 0.759 | 0.725 to 0.785 | 0.683 | 0.659 to 0.705 |
| fused:soa / base:soa | 0.952 | 0.923 to 1.000 | 0.893 | 0.871 to 0.924 |
| scratch:aos / deriv:aos | 0.998 | 0.977 to 1.025 | 1.002 | 0.984 to 1.029 |
| fused:aos / scratch:aos | 0.937 | 0.912 to 0.961 | 0.908 | 0.883 to 0.932 |

Kernels of the traced computations (one GPU, ms per step)

| kernel | base aos | base soa | deriv aos | fused aos | fused soa | scratch aos |
|---|---|---|---|---|---|---|
| derivatives of the unknowns | 2.040 | 0.890 | 0.870 | 0.000 | 0.000 | 0.870 |
| gradients | 0.980 | 0.670 | 0.950 | 1.440 | 1.120 | 0.890 |
| behaviour | 1.540 | 1.210 | 1.500 | 1.500 | 1.230 | 1.500 |
| inner forces | 0.810 | 0.830 | 0.830 | 0.840 | 0.840 | 0.820 |
| restriction (E-vector) | 0.110 | 0.110 | 0.110 | 0.110 | 0.110 | 0.110 |
| restriction transposed | 0.900 | 0.910 | 0.900 | 0.900 | 0.900 | 0.900 |
| all the kernels | 6.730 | 4.960 | 5.520 | 5.130 | 4.550 | 5.430 |
