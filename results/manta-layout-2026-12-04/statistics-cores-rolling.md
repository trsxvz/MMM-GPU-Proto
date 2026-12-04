Time per step (ms), cores, and section CDTI::integrate (ms per step, mean over the processes)

| variant | layout | runs | mean | median | smallest | largest | sd | integrate: runs | mean | median | smallest | largest | sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | soa | 3 | 174.364 | 174.640 | 172.785 | 175.667 | 1.461 |  3 | 148.421 | 148.312 | 146.492 | 150.458 | 1.985 |
| B | soa | 3 | 170.326 | 169.720 | 169.008 | 172.250 | 1.704 |  3 | 144.902 | 144.267 | 143.411 | 147.028 | 1.890 |
| C | aos | 3 | 108.177 | 106.211 | 100.582 | 117.737 | 8.745 |  3 | 83.638 | 81.295 | 77.209 | 92.410 | 7.867 |
| D | rec | 3 | 113.961 | 112.685 | 110.831 | 118.367 | 3.927 |  3 | 79.352 | 78.295 | 75.984 | 83.778 | 4.003 |
| E | aos | 3 | 106.044 | 106.033 | 103.358 | 108.742 | 2.692 |  3 | 81.217 | 80.888 | 79.434 | 83.328 | 1.968 |

Values in the order of the runs:

- A, soa: 174.640 (cores2-rolling-A-round1-6161937/r3-cpu-soa-byNODES-rep1), 175.667 (cores2-rolling-A-round2-6161937/r3-cpu-soa-byNODES-rep1), 172.785 (cores2-rolling-A-round3-6161937/r3-cpu-soa-byNODES-rep1)
- B, soa: 169.720 (cores2-rolling-B-round1-6161937/r3-cpu-soa-byVDIM-rep1), 172.250 (cores2-rolling-B-round2-6161937/r3-cpu-soa-byVDIM-rep1), 169.008 (cores2-rolling-B-round3-6161937/r3-cpu-soa-byVDIM-rep1)
- C, aos: 106.211 (cores2-rolling-C-round1-6161937/r3-cpu-aos-byVDIM-rep1), 117.737 (cores2-rolling-C-round2-6161937/r3-cpu-aos-byVDIM-rep1), 100.582 (cores2-rolling-C-round3-6161937/r3-cpu-aos-byVDIM-rep1)
- D, rec: 118.367 (cores2-rolling-D-round1-6161937/r3-cpu-rec-byVDIM-rep1), 112.685 (cores2-rolling-D-round2-6161937/r3-cpu-rec-byVDIM-rep1), 110.831 (cores2-rolling-D-round3-6161937/r3-cpu-rec-byVDIM-rep1)
- E, aos: 106.033 (cores2-rolling-E-round1-6161937/r3-cpu-aos-byNODES-rep1), 103.358 (cores2-rolling-E-round2-6161937/r3-cpu-aos-byNODES-rep1), 108.742 (cores2-rolling-E-round3-6161937/r3-cpu-aos-byNODES-rep1)

Ratios of the means (bootstrap interval at 95 %)

| ratio | per step | interval | integrate | interval |
|---|---|---|---|---|
| A:soa / C:aos | 1.612 | 1.484 to 1.730 | 1.775 | 1.613 to 1.915 |
| B:soa / C:aos | 1.575 | 1.449 to 1.691 | 1.732 | 1.571 to 1.873 |
| D:rec / C:aos | 1.053 | 0.973 to 1.137 | 0.949 | 0.859 to 1.043 |
| E:aos / C:aos | 0.980 | 0.907 to 1.054 | 0.971 | 0.884 to 1.052 |
| B:soa / A:soa | 0.977 | 0.965 to 0.988 | 0.976 | 0.960 to 0.993 |
| D:rec / E:aos | 1.075 | 1.033 to 1.117 | 0.977 | 0.930 to 1.032 |
