### All the runs

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| charpy-n2-A-6139077 | gpu aos | 5 | 9.037 | 9.033 | 9.003 | 9.072 | 0.031 | 0.34 | 9.066, 9.003, 9.072, 9.033, 9.013 |
| charpy-n2-A-6139077 | gpu soa | 5 | 7.087 | 6.978 | 6.970 | 7.463 | 0.213 | 3.00 | 6.978, 6.973, 7.463, 7.051, 6.970 |
| charpy-n2-A-6139077 | cpu aos | 1 | 134.173 | - | - | - | - | - | 134.173 |
| charpy-n2-A-6139077 | cpu soa | 1 | 188.790 | - | - | - | - | - | 188.790 |
| charpy-n2-B-6139196 | gpu aos | 5 | 9.074 | 9.079 | 9.005 | 9.131 | 0.052 | 0.57 | 9.131, 9.079, 9.043, 9.114, 9.005 |
| charpy-n2-B-6139196 | gpu soa | 5 | 7.264 | 7.116 | 7.107 | 7.718 | 0.263 | 3.62 | 7.107, 7.109, 7.116, 7.718, 7.272 |
| charpy-n2-B-6139196 | cpu aos | 1 | 134.723 | - | - | - | - | - | 134.723 |
| charpy-n2-B-6139196 | cpu soa | 1 | 188.044 | - | - | - | - | - | 188.044 |
| all | gpu aos | 10 | 9.056 | 9.054 | 9.003 | 9.131 | 0.045 | 0.49 | |
| all | gpu soa | 10 | 7.176 | 7.108 | 6.970 | 7.718 | 0.244 | 3.40 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | charpy-n2-A-6139077 | 1.275 | 1.295 | 1.206 to 1.302 | 1.241 to 1.297 |
| GPUs: AoS / SoA | charpy-n2-B-6139196 | 1.249 | 1.276 | 1.167 to 1.285 | 1.210 to 1.278 |
| GPUs: AoS / SoA | all | 1.262 | 1.274 | 1.166 to 1.310 | 1.237 to 1.283 |
| cores AoS / GPUs AoS | charpy-n2-A-6139077 | 14.85 | 14.85 | 14.79 to 14.90 | |
| cores AoS / GPUs AoS | charpy-n2-B-6139196 | 14.85 | 14.84 | 14.75 to 14.96 | |
| cores AoS / GPUs AoS | all | 14.85 | | 14.85 to 14.85 (allocations) | |
| cores AoS / GPUs SoA | charpy-n2-A-6139077 | 18.93 | 19.23 | 17.98 to 19.25 | |
| cores AoS / GPUs SoA | charpy-n2-B-6139196 | 18.55 | 18.93 | 17.46 to 18.96 | |
| cores AoS / GPUs SoA | all | 18.74 | | 18.55 to 18.93 (allocations) | |
| cores SoA / cores AoS | charpy-n2-A-6139077 | 1.41 | 1.41 | 1.41 to 1.41 | |
| cores SoA / cores AoS | charpy-n2-B-6139196 | 1.40 | 1.40 | 1.40 to 1.40 | |
| cores SoA / cores AoS | all | 1.40 | | 1.40 to 1.41 (allocations) | |

