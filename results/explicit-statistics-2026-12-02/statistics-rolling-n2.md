### All the runs

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| rolling-n2-A-6139078 | gpu aos | 5 | 9.667 | 9.558 | 9.487 | 10.193 | 0.296 | 3.06 | 9.527, 9.558, 10.193, 9.487, 9.572 |
| rolling-n2-A-6139078 | gpu soa | 5 | 7.488 | 7.470 | 7.458 | 7.555 | 0.040 | 0.54 | 7.458, 7.463, 7.555, 7.494, 7.470 |
| rolling-n2-A-6139078 | cpu aos | 1 | 133.540 | - | - | - | - | - | 133.540 |
| rolling-n2-A-6139078 | cpu soa | 1 | 186.841 | - | - | - | - | - | 186.841 |
| rolling-n2-B-6139197 | gpu aos | 5 | 9.602 | 9.647 | 9.520 | 9.658 | 0.071 | 0.74 | 9.520, 9.658, 9.658, 9.647, 9.530 |
| rolling-n2-B-6139197 | gpu soa | 5 | 7.478 | 7.478 | 7.430 | 7.510 | 0.030 | 0.40 | 7.478, 7.510, 7.494, 7.475, 7.430 |
| rolling-n2-B-6139197 | cpu aos | 1 | 134.209 | - | - | - | - | - | 134.209 |
| rolling-n2-B-6139197 | cpu soa | 1 | 182.775 | - | - | - | - | - | 182.775 |
| all | gpu aos | 10 | 9.635 | 9.565 | 9.487 | 10.193 | 0.206 | 2.14 | |
| all | gpu soa | 10 | 7.483 | 7.477 | 7.430 | 7.555 | 0.034 | 0.45 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | rolling-n2-A-6139078 | 1.291 | 1.280 | 1.256 to 1.367 | 1.269 to 1.328 |
| GPUs: AoS / SoA | rolling-n2-B-6139197 | 1.284 | 1.290 | 1.268 to 1.300 | 1.276 to 1.293 |
| GPUs: AoS / SoA | all | 1.288 | 1.279 | 1.256 to 1.372 | 1.275 to 1.306 |
| cores AoS / GPUs AoS | rolling-n2-A-6139078 | 13.81 | 13.97 | 13.10 to 14.08 | |
| cores AoS / GPUs AoS | rolling-n2-B-6139197 | 13.98 | 13.91 | 13.90 to 14.10 | |
| cores AoS / GPUs AoS | all | 13.89 | | 13.81 to 13.98 (allocations) | |
| cores AoS / GPUs SoA | rolling-n2-A-6139078 | 17.83 | 17.88 | 17.68 to 17.91 | |
| cores AoS / GPUs SoA | rolling-n2-B-6139197 | 17.95 | 17.95 | 17.87 to 18.06 | |
| cores AoS / GPUs SoA | all | 17.89 | | 17.83 to 17.95 (allocations) | |
| cores SoA / cores AoS | rolling-n2-A-6139078 | 1.40 | 1.40 | 1.40 to 1.40 | |
| cores SoA / cores AoS | rolling-n2-B-6139197 | 1.36 | 1.36 | 1.36 to 1.36 | |
| cores SoA / cores AoS | all | 1.38 | | 1.36 to 1.40 (allocations) | |

