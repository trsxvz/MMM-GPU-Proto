### All the runs

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| rolling-n1-A-6139076 | gpu aos | 5 | 18.419 | 17.898 | 17.861 | 20.003 | 0.921 | 5.00 | 17.898, 17.870, 20.003, 17.861, 18.465 |
| rolling-n1-A-6139076 | gpu soa | 5 | 13.841 | 13.823 | 13.802 | 13.920 | 0.046 | 0.33 | 13.920, 13.841, 13.802, 13.823, 13.819 |
| rolling-n1-A-6139076 | cpu aos | 1 | 252.731 | - | - | - | - | - | 252.731 |
| rolling-n1-A-6139076 | cpu soa | 1 | 395.934 | - | - | - | - | - | 395.934 |
| rolling-n1-B-6139195 | gpu aos | 5 | 17.750 | 17.746 | 17.728 | 17.775 | 0.017 | 0.10 | 17.728, 17.746, 17.756, 17.745, 17.775 |
| rolling-n1-B-6139195 | gpu soa | 5 | 14.042 | 13.960 | 13.894 | 14.444 | 0.227 | 1.61 | 13.894, 13.984, 13.960, 13.931, 14.444 |
| rolling-n1-B-6139195 | cpu aos | 1 | 249.532 | - | - | - | - | - | 249.532 |
| rolling-n1-B-6139195 | cpu soa | 1 | 398.101 | - | - | - | - | - | 398.101 |
| all | gpu aos | 10 | 18.085 | 17.818 | 17.728 | 20.003 | 0.709 | 3.92 | |
| all | gpu soa | 10 | 13.942 | 13.907 | 13.802 | 14.444 | 0.187 | 1.34 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | rolling-n1-A-6139076 | 1.331 | 1.295 | 1.283 to 1.449 | 1.291 to 1.391 |
| GPUs: AoS / SoA | rolling-n1-B-6139195 | 1.264 | 1.271 | 1.227 to 1.279 | 1.246 to 1.275 |
| GPUs: AoS / SoA | all | 1.297 | 1.281 | 1.227 to 1.449 | 1.274 to 1.328 |
| cores AoS / GPUs AoS | rolling-n1-A-6139076 | 13.72 | 14.12 | 12.63 to 14.15 | |
| cores AoS / GPUs AoS | rolling-n1-B-6139195 | 14.06 | 14.06 | 14.04 to 14.08 | |
| cores AoS / GPUs AoS | all | 13.89 | | 13.72 to 14.06 (allocations) | |
| cores AoS / GPUs SoA | rolling-n1-A-6139076 | 18.26 | 18.28 | 18.16 to 18.31 | |
| cores AoS / GPUs SoA | rolling-n1-B-6139195 | 17.77 | 17.88 | 17.28 to 17.96 | |
| cores AoS / GPUs SoA | all | 18.01 | | 17.77 to 18.26 (allocations) | |
| cores SoA / cores AoS | rolling-n1-A-6139076 | 1.57 | 1.57 | 1.57 to 1.57 | |
| cores SoA / cores AoS | rolling-n1-B-6139195 | 1.60 | 1.60 | 1.60 to 1.60 | |
| cores SoA / cores AoS | all | 1.58 | | 1.57 to 1.60 (allocations) | |

