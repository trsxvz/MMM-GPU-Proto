### All the runs

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| xa-rolling-n2-6143603 | gpu aos | 5 | 8.473 | 8.267 | 8.216 | 8.958 | 0.337 | 3.98 | 8.697, 8.227, 8.267, 8.216, 8.958 |
| xa-rolling-n2-6143603 | gpu soa | 5 | 6.286 | 6.220 | 6.169 | 6.595 | 0.175 | 2.79 | 6.169, 6.595, 6.239, 6.204, 6.220 |
| xa-rolling-n2-6143603 | cpu aos | 1 | 119.144 | - | - | - | - | - | 119.144 |
| xa-rolling-n2-6143603 | cpu soa | 1 | 167.057 | - | - | - | - | - | 167.057 |
| all | gpu aos | 5 | 8.473 | 8.267 | 8.216 | 8.958 | 0.337 | 3.98 | |
| all | gpu soa | 5 | 6.286 | 6.220 | 6.169 | 6.595 | 0.175 | 2.79 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | xa-rolling-n2-6143603 | 1.348 | 1.329 | 1.246 to 1.452 | 1.296 to 1.400 |
| GPUs: AoS / SoA | all | 1.348 | 1.329 | 1.246 to 1.452 | 1.296 to 1.400 |
| cores AoS / GPUs AoS | xa-rolling-n2-6143603 | 14.06 | 14.41 | 13.30 to 14.50 | |
| cores AoS / GPUs SoA | xa-rolling-n2-6143603 | 18.96 | 19.16 | 18.06 to 19.31 | |
| cores SoA / cores AoS | xa-rolling-n2-6143603 | 1.40 | 1.40 | 1.40 to 1.40 | |

### Without r3-gpu-aos-byVDIM-rep1 of xa-rolling-n2-6143603, r3-gpu-aos-byVDIM-rep5 of xa-rolling-n2-6143603

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| xa-rolling-n2-6143603 | gpu aos | 3 | 8.236 | 8.227 | 8.216 | 8.267 | 0.027 | 0.33 | 8.227, 8.267, 8.216 |
| xa-rolling-n2-6143603 | gpu soa | 5 | 6.286 | 6.220 | 6.169 | 6.595 | 0.175 | 2.79 | 6.169, 6.595, 6.239, 6.204, 6.220 |
| xa-rolling-n2-6143603 | cpu aos | 1 | 119.144 | - | - | - | - | - | 119.144 |
| xa-rolling-n2-6143603 | cpu soa | 1 | 167.057 | - | - | - | - | - | 167.057 |
| all | gpu aos | 3 | 8.236 | 8.227 | 8.216 | 8.267 | 0.027 | 0.33 | |
| all | gpu soa | 5 | 6.286 | 6.220 | 6.169 | 6.595 | 0.175 | 2.79 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | xa-rolling-n2-6143603 | 1.310 | 1.323 | 1.246 to 1.340 | 1.278 to 1.331 |
| GPUs: AoS / SoA | all | 1.310 | 1.323 | 1.246 to 1.340 | 1.278 to 1.331 |
| cores AoS / GPUs AoS | xa-rolling-n2-6143603 | 14.47 | 14.48 | 14.41 to 14.50 | |
| cores AoS / GPUs SoA | xa-rolling-n2-6143603 | 18.96 | 19.16 | 18.06 to 19.31 | |
| cores SoA / cores AoS | xa-rolling-n2-6143603 | 1.40 | 1.40 | 1.40 to 1.40 | |

