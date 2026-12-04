Time per step (ms), cores, and section CDTI::integrate (ms per step, mean over the processes)

| variant | layout | runs | mean | median | smallest | largest | sd | integrate: runs | mean | median | smallest | largest | sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | soa | 3 | 181.146 | 181.267 | 179.602 | 182.570 | 1.488 |  3 | 153.579 | 153.468 | 152.440 | 154.827 | 1.197 |
| B | soa | 3 | 181.264 | 179.813 | 177.969 | 186.008 | 4.211 |  3 | 153.744 | 151.618 | 151.519 | 158.094 | 3.768 |
| C | aos | 3 | 106.271 | 104.287 | 103.320 | 111.205 | 4.300 |  3 | 81.329 | 79.970 | 78.974 | 85.044 | 3.255 |
| D | rec | 3 | 121.444 | 120.338 | 119.424 | 124.571 | 2.746 |  3 | 85.171 | 84.097 | 83.520 | 87.898 | 2.378 |
| E | aos | 3 | 107.541 | 105.573 | 104.371 | 112.680 | 4.491 |  3 | 81.891 | 80.441 | 79.256 | 85.976 | 3.587 |

Values in the order of the runs:

- A, soa: 182.570 (cores2-charpy-A-round1-6161887/r3-cpu-soa-byNODES-rep1), 179.602 (cores2-charpy-A-round2-6161887/r3-cpu-soa-byNODES-rep1), 181.267 (cores2-charpy-A-round3-6161887/r3-cpu-soa-byNODES-rep1)
- B, soa: 186.008 (cores2-charpy-B-round1-6161887/r3-cpu-soa-byVDIM-rep1), 177.969 (cores2-charpy-B-round2-6161887/r3-cpu-soa-byVDIM-rep1), 179.813 (cores2-charpy-B-round3-6161887/r3-cpu-soa-byVDIM-rep1)
- C, aos: 111.205 (cores2-charpy-C-round1-6161887/r3-cpu-aos-byVDIM-rep1), 103.320 (cores2-charpy-C-round2-6161887/r3-cpu-aos-byVDIM-rep1), 104.287 (cores2-charpy-C-round3-6161887/r3-cpu-aos-byVDIM-rep1)
- D, rec: 120.338 (cores2-charpy-D-round1-6161887/r3-cpu-rec-byVDIM-rep1), 119.424 (cores2-charpy-D-round2-6161887/r3-cpu-rec-byVDIM-rep1), 124.571 (cores2-charpy-D-round3-6161887/r3-cpu-rec-byVDIM-rep1)
- E, aos: 104.371 (cores2-charpy-E-round1-6161887/r3-cpu-aos-byNODES-rep1), 105.573 (cores2-charpy-E-round2-6161887/r3-cpu-aos-byNODES-rep1), 112.680 (cores2-charpy-E-round3-6161887/r3-cpu-aos-byNODES-rep1)

Ratios of the means (bootstrap interval at 95 %)

| ratio | per step | interval | integrate | interval |
|---|---|---|---|---|
| A:soa / C:aos | 1.705 | 1.633 to 1.757 | 1.888 | 1.810 to 1.947 |
| B:soa / C:aos | 1.706 | 1.634 to 1.775 | 1.890 | 1.808 to 1.966 |
| D:rec / C:aos | 1.143 | 1.095 to 1.188 | 1.047 | 1.002 to 1.092 |
| E:aos / C:aos | 1.012 | 0.962 to 1.064 | 1.007 | 0.956 to 1.061 |
| B:soa / A:soa | 1.001 | 0.980 to 1.024 | 1.001 | 0.982 to 1.027 |
| D:rec / E:aos | 1.129 | 1.080 to 1.176 | 1.040 | 0.993 to 1.088 |
