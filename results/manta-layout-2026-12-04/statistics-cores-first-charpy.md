Time per step (ms), cores, and section CDTI::integrate (ms per step, mean over the processes)

| variant | layout | runs | mean | median | smallest | largest | sd | integrate: runs | mean | median | smallest | largest | sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | soa | 3 | 312.184 | 309.859 | 307.414 | 319.279 | 6.265 |  3 | 254.325 | 252.446 | 248.776 | 261.755 | 6.691 |
| B | soa | 3 | 309.882 | 310.429 | 307.332 | 311.884 | 2.325 |  3 | 252.576 | 252.666 | 250.487 | 254.575 | 2.046 |
| C | aos | 3 | 117.565 | 116.619 | 116.426 | 119.649 | 1.808 |  3 | 83.723 | 82.821 | 82.351 | 85.996 | 1.983 |
| D | rec | 3 | 139.663 | 134.113 | 132.342 | 152.533 | 11.181 |  3 | 93.227 | 87.763 | 86.459 | 105.459 | 10.613 |
| E | aos | 3 | 124.130 | 123.147 | 119.907 | 129.336 | 4.791 |  3 | 88.461 | 86.404 | 85.162 | 93.818 | 4.681 |

Values in the order of the runs:

- A, soa: 319.279 (cores-charpy-A-round1-6161722/r3-cpu-soa-byNODES-rep1), 309.859 (cores-charpy-A-round2-6161722/r3-cpu-soa-byNODES-rep1), 307.414 (cores-charpy-A-round3-6161722/r3-cpu-soa-byNODES-rep1)
- B, soa: 307.332 (cores-charpy-B-round1-6161722/r3-cpu-soa-byVDIM-rep1), 310.429 (cores-charpy-B-round2-6161722/r3-cpu-soa-byVDIM-rep1), 311.884 (cores-charpy-B-round3-6161722/r3-cpu-soa-byVDIM-rep1)
- C, aos: 116.619 (cores-charpy-C-round1-6161722/r3-cpu-aos-byVDIM-rep1), 119.649 (cores-charpy-C-round2-6161722/r3-cpu-aos-byVDIM-rep1), 116.426 (cores-charpy-C-round3-6161722/r3-cpu-aos-byVDIM-rep1)
- D, rec: 134.113 (cores-charpy-D-round1-6161722/r3-cpu-rec-byVDIM-rep1), 152.533 (cores-charpy-D-round2-6161722/r3-cpu-rec-byVDIM-rep1), 132.342 (cores-charpy-D-round3-6161722/r3-cpu-rec-byVDIM-rep1)
- E, aos: 123.147 (cores-charpy-E-round1-6161722/r3-cpu-aos-byNODES-rep1), 129.336 (cores-charpy-E-round2-6161722/r3-cpu-aos-byNODES-rep1), 119.907 (cores-charpy-E-round3-6161722/r3-cpu-aos-byNODES-rep1)

Ratios of the means (bootstrap interval at 95 %)

| ratio | per step | interval | integrate | interval |
|---|---|---|---|---|
| A:soa / C:aos | 2.655 | 2.598 to 2.715 | 3.038 | 2.943 to 3.135 |
| B:soa / C:aos | 2.636 | 2.590 to 2.673 | 3.017 | 2.944 to 3.078 |
| D:rec / C:aos | 1.188 | 1.120 to 1.297 | 1.114 | 1.023 to 1.257 |
| E:aos / C:aos | 1.056 | 1.020 to 1.100 | 1.057 | 1.008 to 1.118 |
| B:soa / A:soa | 0.993 | 0.972 to 1.010 | 0.993 | 0.967 to 1.016 |
| D:rec / E:aos | 1.125 | 1.044 to 1.221 | 1.054 | 0.951 to 1.187 |
