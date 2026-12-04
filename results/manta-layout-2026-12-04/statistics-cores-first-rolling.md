Time per step (ms), cores, and section CDTI::integrate (ms per step, mean over the processes)

| variant | layout | runs | mean | median | smallest | largest | sd | integrate: runs | mean | median | smallest | largest | sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | soa | 3 | 282.623 | 284.962 | 276.102 | 286.806 | 5.723 |  3 | 230.044 | 229.352 | 225.769 | 235.011 | 4.660 |
| B | soa | 3 | 278.714 | 279.539 | 276.033 | 280.569 | 2.378 |  3 | 227.444 | 227.611 | 225.725 | 228.996 | 1.642 |
| C | aos | 3 | 113.116 | 113.407 | 110.996 | 114.945 | 1.990 |  3 | 81.965 | 82.544 | 79.603 | 83.749 | 2.133 |
| D | rec | 3 | 125.599 | 126.324 | 122.523 | 127.949 | 2.785 |  3 | 83.449 | 84.326 | 80.660 | 85.360 | 2.470 |
| E | aos | 3 | 115.343 | 116.672 | 111.109 | 118.249 | 3.751 |  3 | 83.135 | 84.367 | 79.395 | 85.644 | 3.301 |

Values in the order of the runs:

- A, soa: 286.806 (cores-rolling-A-round1-6161723/r3-cpu-soa-byNODES-rep1), 284.962 (cores-rolling-A-round2-6161723/r3-cpu-soa-byNODES-rep1), 276.102 (cores-rolling-A-round3-6161723/r3-cpu-soa-byNODES-rep1)
- B, soa: 280.569 (cores-rolling-B-round1-6161723/r3-cpu-soa-byVDIM-rep1), 279.539 (cores-rolling-B-round2-6161723/r3-cpu-soa-byVDIM-rep1), 276.033 (cores-rolling-B-round3-6161723/r3-cpu-soa-byVDIM-rep1)
- C, aos: 113.407 (cores-rolling-C-round1-6161723/r3-cpu-aos-byVDIM-rep1), 114.945 (cores-rolling-C-round2-6161723/r3-cpu-aos-byVDIM-rep1), 110.996 (cores-rolling-C-round3-6161723/r3-cpu-aos-byVDIM-rep1)
- D, rec: 126.324 (cores-rolling-D-round1-6161723/r3-cpu-rec-byVDIM-rep1), 127.949 (cores-rolling-D-round2-6161723/r3-cpu-rec-byVDIM-rep1), 122.523 (cores-rolling-D-round3-6161723/r3-cpu-rec-byVDIM-rep1)
- E, aos: 111.109 (cores-rolling-E-round1-6161723/r3-cpu-aos-byNODES-rep1), 116.672 (cores-rolling-E-round2-6161723/r3-cpu-aos-byNODES-rep1), 118.249 (cores-rolling-E-round3-6161723/r3-cpu-aos-byNODES-rep1)

Ratios of the means (bootstrap interval at 95 %)

| ratio | per step | interval | integrate | interval |
|---|---|---|---|---|
| A:soa / C:aos | 2.499 | 2.439 to 2.560 | 2.807 | 2.723 to 2.893 |
| B:soa / C:aos | 2.464 | 2.422 to 2.510 | 2.775 | 2.716 to 2.851 |
| D:rec / C:aos | 1.110 | 1.082 to 1.139 | 1.018 | 0.982 to 1.054 |
| E:aos / C:aos | 1.020 | 0.983 to 1.053 | 1.014 | 0.969 to 1.058 |
| B:soa / A:soa | 0.986 | 0.969 to 1.008 | 0.989 | 0.968 to 1.007 |
| D:rec / E:aos | 1.089 | 1.052 to 1.130 | 1.004 | 0.961 to 1.051 |
