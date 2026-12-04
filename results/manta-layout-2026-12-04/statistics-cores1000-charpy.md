Time per step (ms), cores, and section CDTI::integrate (ms per step, mean over the processes)

| variant | layout | runs | mean | median | smallest | largest | sd | integrate: runs | mean | median | smallest | largest | sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | soa | 3 | 191.119 | 191.532 | 188.254 | 193.571 | 2.682 |  3 | 162.931 | 163.554 | 159.923 | 165.314 | 2.749 |
| B | soa | 3 | 188.039 | 187.945 | 187.256 | 188.915 | 0.834 |  3 | 160.082 | 160.033 | 159.194 | 161.018 | 0.913 |
| C | aos | 3 | 117.794 | 118.211 | 116.827 | 118.345 | 0.841 |  3 | 92.195 | 92.577 | 91.257 | 92.751 | 0.817 |
| D | rec | 3 | 127.669 | 127.864 | 126.987 | 128.156 | 0.608 |  3 | 91.085 | 91.403 | 90.355 | 91.497 | 0.634 |

Values in the order of the runs:

- A, soa: 188.254 (cores1000-charpy-A-round1-6162284/r3-cpu-soa-byNODES-rep1), 193.571 (cores1000-charpy-A-round2-6162284/r3-cpu-soa-byNODES-rep1), 191.532 (cores1000-charpy-A-round3-6162284/r3-cpu-soa-byNODES-rep1)
- B, soa: 188.915 (cores1000-charpy-B-round1-6162284/r3-cpu-soa-byVDIM-rep1), 187.256 (cores1000-charpy-B-round2-6162284/r3-cpu-soa-byVDIM-rep1), 187.945 (cores1000-charpy-B-round3-6162284/r3-cpu-soa-byVDIM-rep1)
- C, aos: 116.827 (cores1000-charpy-C-round1-6162284/r3-cpu-aos-byVDIM-rep1), 118.211 (cores1000-charpy-C-round2-6162284/r3-cpu-aos-byVDIM-rep1), 118.345 (cores1000-charpy-C-round3-6162284/r3-cpu-aos-byVDIM-rep1)
- D, rec: 126.987 (cores1000-charpy-D-round1-6162284/r3-cpu-rec-byVDIM-rep1), 127.864 (cores1000-charpy-D-round2-6162284/r3-cpu-rec-byVDIM-rep1), 128.156 (cores1000-charpy-D-round3-6162284/r3-cpu-rec-byVDIM-rep1)

Ratios of the means (bootstrap interval at 95 %)

| ratio | per step | interval | integrate | interval |
|---|---|---|---|---|
| A:soa / C:aos | 1.622 | 1.599 to 1.645 | 1.767 | 1.736 to 1.796 |
| B:soa / C:aos | 1.596 | 1.585 to 1.610 | 1.736 | 1.720 to 1.754 |
| D:rec / C:aos | 1.084 | 1.076 to 1.093 | 0.988 | 0.979 to 0.998 |
| B:soa / A:soa | 0.984 | 0.971 to 0.998 | 0.983 | 0.968 to 0.999 |
| D:rec / A:soa | 0.668 | 0.660 to 0.678 | 0.559 | 0.551 to 0.569 |
| D:rec / B:soa | 0.679 | 0.675 to 0.683 | 0.569 | 0.564 to 0.574 |
