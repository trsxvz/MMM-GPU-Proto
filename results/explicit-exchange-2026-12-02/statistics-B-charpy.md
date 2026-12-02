### All the runs

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| xb-charpy-n2-jacobians-6144160 | gpu aos | 5 | 7.764 | 7.682 | 7.613 | 8.031 | 0.170 | 2.19 | 7.663, 8.031, 7.613, 7.682, 7.828 |
| xb-charpy-n2-jacobians-6144160 | gpu soa | 5 | 5.922 | 5.829 | 5.747 | 6.357 | 0.246 | 4.15 | 5.829, 5.747, 5.824, 5.856, 6.357 |
| xb-charpy-n2-jacobians-6144160 | cpu aos | 1 | 130.741 | - | - | - | - | - | 130.741 |
| xb-charpy-n2-jacobians-6144160 | cpu soa | 1 | 189.929 | - | - | - | - | - | 189.929 |
| all | gpu aos | 5 | 7.764 | 7.682 | 7.613 | 8.031 | 0.170 | 2.19 | |
| all | gpu soa | 5 | 5.922 | 5.829 | 5.747 | 6.357 | 0.246 | 4.15 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | xb-charpy-n2-jacobians-6144160 | 1.311 | 1.318 | 1.198 to 1.397 | 1.260 to 1.354 |
| GPUs: AoS / SoA | all | 1.311 | 1.318 | 1.198 to 1.397 | 1.260 to 1.354 |
| cores AoS / GPUs AoS | xb-charpy-n2-jacobians-6144160 | 16.84 | 17.02 | 16.28 to 17.17 | |
| cores AoS / GPUs SoA | xb-charpy-n2-jacobians-6144160 | 22.08 | 22.43 | 20.57 to 22.75 | |
| cores SoA / cores AoS | xb-charpy-n2-jacobians-6144160 | 1.45 | 1.45 | 1.45 to 1.45 | |

### Without r3-gpu-aos-byNODES-rep2 of xb-charpy-n2-jacobians-6144160, r3-gpu-soa-byNODES-rep5 of xb-charpy-n2-jacobians-6144160

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| xb-charpy-n2-jacobians-6144160 | gpu aos | 4 | 7.697 | 7.673 | 7.613 | 7.828 | 0.092 | 1.20 | 7.663, 7.613, 7.682, 7.828 |
| xb-charpy-n2-jacobians-6144160 | gpu soa | 4 | 5.814 | 5.826 | 5.747 | 5.856 | 0.047 | 0.80 | 5.829, 5.747, 5.824, 5.856 |
| xb-charpy-n2-jacobians-6144160 | cpu aos | 1 | 130.741 | - | - | - | - | - | 130.741 |
| xb-charpy-n2-jacobians-6144160 | cpu soa | 1 | 189.929 | - | - | - | - | - | 189.929 |
| all | gpu aos | 4 | 7.697 | 7.673 | 7.613 | 7.828 | 0.092 | 1.20 | |
| all | gpu soa | 4 | 5.814 | 5.826 | 5.747 | 5.856 | 0.047 | 0.80 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | xb-charpy-n2-jacobians-6144160 | 1.324 | 1.317 | 1.300 to 1.362 | 1.309 to 1.341 |
| GPUs: AoS / SoA | all | 1.324 | 1.317 | 1.300 to 1.362 | 1.309 to 1.341 |
| cores AoS / GPUs AoS | xb-charpy-n2-jacobians-6144160 | 16.99 | 17.04 | 16.70 to 17.17 | |
| cores AoS / GPUs SoA | xb-charpy-n2-jacobians-6144160 | 22.49 | 22.44 | 22.33 to 22.75 | |
| cores SoA / cores AoS | xb-charpy-n2-jacobians-6144160 | 1.45 | 1.45 | 1.45 to 1.45 | |

