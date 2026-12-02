### All the runs

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| charpy-n1-A-6139075 | gpu aos | 5 | 17.291 | 17.299 | 17.199 | 17.384 | 0.069 | 0.40 | 17.199, 17.317, 17.384, 17.299, 17.255 |
| charpy-n1-A-6139075 | gpu soa | 5 | 13.708 | 13.642 | 13.477 | 13.955 | 0.200 | 1.46 | 13.642, 13.955, 13.875, 13.590, 13.477 |
| charpy-n1-A-6139075 | cpu aos | 1 | 262.285 | - | - | - | - | - | 262.285 |
| charpy-n1-A-6139075 | cpu soa | 1 | 407.072 | - | - | - | - | - | 407.072 |
| charpy-n1-B-6139194 | gpu aos | 5 | 17.152 | 17.158 | 17.129 | 17.170 | 0.017 | 0.10 | 17.129, 17.158, 17.141, 17.162, 17.170 |
| charpy-n1-B-6139194 | gpu soa | 5 | 13.411 | 13.384 | 13.365 | 13.518 | 0.063 | 0.47 | 13.384, 13.417, 13.518, 13.365, 13.373 |
| charpy-n1-B-6139194 | cpu aos | 1 | 262.684 | - | - | - | - | - | 262.684 |
| charpy-n1-B-6139194 | cpu soa | 1 | 411.998 | - | - | - | - | - | 411.998 |
| charpy-n1-C-6139297 | gpu aos | 2 | 17.427 | 17.427 | 17.415 | 17.439 | 0.017 | 0.10 | 17.439, 17.415 |
| charpy-n1-C-6139297 | gpu soa | 2 | 13.609 | 13.609 | 13.609 | 13.609 | 0.000 | 0.00 | 13.609, 13.609 |
| charpy-n1-C-6139297 | cpu aos | 1 | 275.411 | - | - | - | - | - | 275.411 |
| charpy-n1-C-6139297 | cpu soa | 1 | 432.504 | - | - | - | - | - | 432.504 |
| all | gpu aos | 12 | 17.256 | 17.227 | 17.129 | 17.439 | 0.112 | 0.65 | |
| all | gpu soa | 12 | 13.568 | 13.554 | 13.365 | 13.955 | 0.191 | 1.41 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | charpy-n1-A-6139075 | 1.261 | 1.268 | 1.232 to 1.290 | 1.246 to 1.276 |
| GPUs: AoS / SoA | charpy-n1-B-6139194 | 1.279 | 1.282 | 1.267 to 1.285 | 1.274 to 1.283 |
| GPUs: AoS / SoA | charpy-n1-C-6139297 | 1.281 | 1.281 | 1.280 to 1.281 | 1.280 to 1.281 |
| GPUs: AoS / SoA | all | 1.272 | 1.271 | 1.227 to 1.305 | 1.265 to 1.278 |
| cores AoS / GPUs AoS | charpy-n1-A-6139075 | 15.17 | 15.16 | 15.09 to 15.25 | |
| cores AoS / GPUs AoS | charpy-n1-B-6139194 | 15.32 | 15.31 | 15.30 to 15.34 | |
| cores AoS / GPUs AoS | charpy-n1-C-6139297 | 15.80 | 15.80 | 15.79 to 15.81 | |
| cores AoS / GPUs AoS | all | 15.43 | | 15.17 to 15.80 (allocations) | |
| cores AoS / GPUs SoA | charpy-n1-A-6139075 | 19.13 | 19.23 | 18.80 to 19.46 | |
| cores AoS / GPUs SoA | charpy-n1-B-6139194 | 19.59 | 19.63 | 19.43 to 19.65 | |
| cores AoS / GPUs SoA | charpy-n1-C-6139297 | 20.24 | 20.24 | 20.24 to 20.24 | |
| cores AoS / GPUs SoA | all | 19.65 | | 19.13 to 20.24 (allocations) | |
| cores SoA / cores AoS | charpy-n1-A-6139075 | 1.55 | 1.55 | 1.55 to 1.55 | |
| cores SoA / cores AoS | charpy-n1-B-6139194 | 1.57 | 1.57 | 1.57 to 1.57 | |
| cores SoA / cores AoS | charpy-n1-C-6139297 | 1.57 | 1.57 | 1.57 to 1.57 | |
| cores SoA / cores AoS | all | 1.56 | | 1.55 to 1.57 (allocations) | |

