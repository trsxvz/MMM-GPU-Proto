### All the runs

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| xb-rolling-n2-jacobians-6144161 | gpu aos | 5 | 8.470 | 8.306 | 8.212 | 9.187 | 0.405 | 4.78 | 8.365, 8.281, 8.212, 8.306, 9.187 |
| xb-rolling-n2-jacobians-6144161 | gpu soa | 5 | 6.333 | 6.324 | 6.281 | 6.393 | 0.047 | 0.74 | 6.393, 6.299, 6.324, 6.281, 6.367 |
| xb-rolling-n2-jacobians-6144161 | cpu aos | 1 | 119.928 | - | - | - | - | - | 119.928 |
| xb-rolling-n2-jacobians-6144161 | cpu soa | 1 | 171.036 | - | - | - | - | - | 171.036 |
| all | gpu aos | 5 | 8.470 | 8.306 | 8.212 | 9.187 | 0.405 | 4.78 | |
| all | gpu soa | 5 | 6.333 | 6.324 | 6.281 | 6.393 | 0.047 | 0.74 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | xb-rolling-n2-jacobians-6144161 | 1.338 | 1.313 | 1.285 to 1.463 | 1.301 to 1.396 |
| GPUs: AoS / SoA | all | 1.338 | 1.313 | 1.285 to 1.463 | 1.301 to 1.396 |
| cores AoS / GPUs AoS | xb-rolling-n2-jacobians-6144161 | 14.16 | 14.44 | 13.05 to 14.60 | |
| cores AoS / GPUs SoA | xb-rolling-n2-jacobians-6144161 | 18.94 | 18.96 | 18.76 to 19.09 | |
| cores SoA / cores AoS | xb-rolling-n2-jacobians-6144161 | 1.43 | 1.43 | 1.43 to 1.43 | |

### Without r3-gpu-aos-byNODES-rep5 of xb-rolling-n2-jacobians-6144161

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| xb-rolling-n2-jacobians-6144161 | gpu aos | 4 | 8.291 | 8.293 | 8.212 | 8.365 | 0.063 | 0.76 | 8.365, 8.281, 8.212, 8.306 |
| xb-rolling-n2-jacobians-6144161 | gpu soa | 5 | 6.333 | 6.324 | 6.281 | 6.393 | 0.047 | 0.74 | 6.393, 6.299, 6.324, 6.281, 6.367 |
| xb-rolling-n2-jacobians-6144161 | cpu aos | 1 | 119.928 | - | - | - | - | - | 119.928 |
| xb-rolling-n2-jacobians-6144161 | cpu soa | 1 | 171.036 | - | - | - | - | - | 171.036 |
| all | gpu aos | 4 | 8.291 | 8.293 | 8.212 | 8.365 | 0.063 | 0.76 | |
| all | gpu soa | 5 | 6.333 | 6.324 | 6.281 | 6.393 | 0.047 | 0.74 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | xb-rolling-n2-jacobians-6144161 | 1.309 | 1.311 | 1.285 to 1.332 | 1.298 to 1.320 |
| GPUs: AoS / SoA | all | 1.309 | 1.311 | 1.285 to 1.332 | 1.298 to 1.320 |
| cores AoS / GPUs AoS | xb-rolling-n2-jacobians-6144161 | 14.46 | 14.46 | 14.34 to 14.60 | |
| cores AoS / GPUs SoA | xb-rolling-n2-jacobians-6144161 | 18.94 | 18.96 | 18.76 to 19.09 | |
| cores SoA / cores AoS | xb-rolling-n2-jacobians-6144161 | 1.43 | 1.43 | 1.43 to 1.43 | |

