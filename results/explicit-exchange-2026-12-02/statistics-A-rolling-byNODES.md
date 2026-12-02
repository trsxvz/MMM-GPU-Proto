### All the runs

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| xa-rolling-n2-6143603 | gpu aos | 5 | 8.224 | 8.238 | 8.100 | 8.277 | 0.073 | 0.88 | 8.238, 8.277, 8.100, 8.275, 8.228 |
| xa-rolling-n2-6143603 | gpu soa | 5 | 6.176 | 6.186 | 6.133 | 6.210 | 0.032 | 0.51 | 6.210, 6.133, 6.153, 6.197, 6.186 |
| xa-rolling-n2-6143603 | cpu aos | 1 | 115.343 | - | - | - | - | - | 115.343 |
| xa-rolling-n2-6143603 | cpu soa | 1 | 167.817 | - | - | - | - | - | 167.817 |
| xb-rolling-n2-exchange-6144161 | gpu aos | 5 | 8.389 | 8.267 | 8.181 | 8.841 | 0.264 | 3.14 | 8.181, 8.841, 8.261, 8.267, 8.393 |
| xb-rolling-n2-exchange-6144161 | gpu soa | 5 | 6.481 | 6.374 | 6.269 | 7.004 | 0.298 | 4.60 | 6.269, 6.426, 7.004, 6.333, 6.374 |
| all | gpu aos | 10 | 8.306 | 8.264 | 8.100 | 8.841 | 0.202 | 2.43 | |
| all | gpu soa | 10 | 6.329 | 6.239 | 6.133 | 7.004 | 0.257 | 4.05 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | xa-rolling-n2-6143603 | 1.332 | 1.332 | 1.304 to 1.350 | 1.320 to 1.341 |
| GPUs: AoS / SoA | xb-rolling-n2-exchange-6144161 | 1.294 | 1.297 | 1.168 to 1.410 | 1.238 to 1.348 |
| GPUs: AoS / SoA | all | 1.312 | 1.325 | 1.156 to 1.441 | 1.282 to 1.341 |
| cores AoS / GPUs AoS | xa-rolling-n2-6143603 | 14.03 | 14.00 | 13.93 to 14.24 | |
| cores AoS / GPUs SoA | xa-rolling-n2-6143603 | 18.68 | 18.65 | 18.58 to 18.81 | |
| cores SoA / cores AoS | xa-rolling-n2-6143603 | 1.45 | 1.45 | 1.45 to 1.45 | |

### Without r3-gpu-aos-byNODES-rep2 of xb-rolling-n2-exchange-6144161, r3-gpu-soa-byNODES-rep3 of xb-rolling-n2-exchange-6144161

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| xa-rolling-n2-6143603 | gpu aos | 5 | 8.224 | 8.238 | 8.100 | 8.277 | 0.073 | 0.88 | 8.238, 8.277, 8.100, 8.275, 8.228 |
| xa-rolling-n2-6143603 | gpu soa | 5 | 6.176 | 6.186 | 6.133 | 6.210 | 0.032 | 0.51 | 6.210, 6.133, 6.153, 6.197, 6.186 |
| xa-rolling-n2-6143603 | cpu aos | 1 | 115.343 | - | - | - | - | - | 115.343 |
| xa-rolling-n2-6143603 | cpu soa | 1 | 167.817 | - | - | - | - | - | 167.817 |
| xb-rolling-n2-exchange-6144161 | gpu aos | 4 | 8.276 | 8.264 | 8.181 | 8.393 | 0.087 | 1.06 | 8.181, 8.261, 8.267, 8.393 |
| xb-rolling-n2-exchange-6144161 | gpu soa | 4 | 6.350 | 6.354 | 6.269 | 6.426 | 0.066 | 1.04 | 6.269, 6.426, 6.333, 6.374 |
| all | gpu aos | 9 | 8.247 | 8.261 | 8.100 | 8.393 | 0.079 | 0.96 | |
| all | gpu soa | 9 | 6.253 | 6.210 | 6.133 | 6.426 | 0.103 | 1.65 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | xa-rolling-n2-6143603 | 1.332 | 1.332 | 1.304 to 1.350 | 1.320 to 1.341 |
| GPUs: AoS / SoA | xb-rolling-n2-exchange-6144161 | 1.303 | 1.301 | 1.273 to 1.339 | 1.287 to 1.320 |
| GPUs: AoS / SoA | all | 1.319 | 1.330 | 1.261 to 1.368 | 1.309 to 1.328 |
| cores AoS / GPUs AoS | xa-rolling-n2-6143603 | 14.03 | 14.00 | 13.93 to 14.24 | |
| cores AoS / GPUs SoA | xa-rolling-n2-6143603 | 18.68 | 18.65 | 18.58 to 18.81 | |
| cores SoA / cores AoS | xa-rolling-n2-6143603 | 1.45 | 1.45 | 1.45 to 1.45 | |

