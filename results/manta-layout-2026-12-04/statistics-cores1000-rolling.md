Time per step (ms), cores, and section CDTI::integrate (ms per step, mean over the processes)

| variant | layout | runs | mean | median | smallest | largest | sd | integrate: runs | mean | median | smallest | largest | sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | soa | 3 | 172.555 | 171.722 | 171.465 | 174.478 | 1.670 |  3 | 146.193 | 145.598 | 145.542 | 147.438 | 1.079 |
| B | soa | 3 | 172.327 | 172.515 | 171.719 | 172.747 | 0.539 |  3 | 145.956 | 145.999 | 145.631 | 146.238 | 0.306 |
| C | aos | 3 | 104.566 | 104.204 | 102.381 | 107.113 | 2.387 |  3 | 80.094 | 80.051 | 78.028 | 82.204 | 2.089 |
| D | rec | 3 | 115.534 | 115.350 | 113.328 | 117.924 | 2.304 |  3 | 80.615 | 80.464 | 78.503 | 82.879 | 2.192 |

Values in the order of the runs:

- A, soa: 171.722 (cores1000-rolling-A-round1-6162384/r3-cpu-soa-byNODES-rep1), 174.478 (cores1000-rolling-A-round2-6162384/r3-cpu-soa-byNODES-rep1), 171.465 (cores1000-rolling-A-round3-6162384/r3-cpu-soa-byNODES-rep1)
- B, soa: 172.747 (cores1000-rolling-B-round1-6162384/r3-cpu-soa-byVDIM-rep1), 171.719 (cores1000-rolling-B-round2-6162384/r3-cpu-soa-byVDIM-rep1), 172.515 (cores1000-rolling-B-round3-6162384/r3-cpu-soa-byVDIM-rep1)
- C, aos: 102.381 (cores1000-rolling-C-round1-6162384/r3-cpu-aos-byVDIM-rep1), 107.113 (cores1000-rolling-C-round2-6162384/r3-cpu-aos-byVDIM-rep1), 104.204 (cores1000-rolling-C-round3-6162384/r3-cpu-aos-byVDIM-rep1)
- D, rec: 115.350 (cores1000-rolling-D-round1-6162384/r3-cpu-rec-byVDIM-rep1), 117.924 (cores1000-rolling-D-round2-6162384/r3-cpu-rec-byVDIM-rep1), 113.328 (cores1000-rolling-D-round3-6162384/r3-cpu-rec-byVDIM-rep1)

Ratios of the means (bootstrap interval at 95 %)

| ratio | per step | interval | integrate | interval |
|---|---|---|---|---|
| A:soa / C:aos | 1.650 | 1.612 to 1.685 | 1.825 | 1.779 to 1.873 |
| B:soa / C:aos | 1.648 | 1.610 to 1.682 | 1.822 | 1.776 to 1.870 |
| D:rec / C:aos | 1.105 | 1.074 to 1.137 | 1.006 | 0.971 to 1.043 |
| B:soa / A:soa | 0.999 | 0.988 to 1.007 | 0.998 | 0.990 to 1.004 |
| D:rec / A:soa | 0.670 | 0.657 to 0.683 | 0.551 | 0.537 to 0.567 |
| D:rec / B:soa | 0.670 | 0.658 to 0.684 | 0.552 | 0.538 to 0.568 |
