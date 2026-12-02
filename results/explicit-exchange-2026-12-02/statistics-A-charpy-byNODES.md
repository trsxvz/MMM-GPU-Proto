### All the runs

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| xa-charpy-n2-6143602 | gpu aos | 5 | 8.078 | 7.865 | 7.735 | 8.948 | 0.506 | 6.26 | 7.865, 8.948, 7.735, 8.083, 7.758 |
| xa-charpy-n2-6143602 | gpu soa | 5 | 5.893 | 5.916 | 5.825 | 5.922 | 0.041 | 0.69 | 5.917, 5.916, 5.922, 5.884, 5.825 |
| xa-charpy-n2-6143602 | cpu aos | 1 | 131.101 | - | - | - | - | - | 131.101 |
| xa-charpy-n2-6143602 | cpu soa | 1 | 179.481 | - | - | - | - | - | 179.481 |
| xb-charpy-n2-exchange-6144160 | gpu aos | 5 | 7.610 | 7.606 | 7.518 | 7.689 | 0.066 | 0.87 | 7.606, 7.657, 7.518, 7.582, 7.689 |
| xb-charpy-n2-exchange-6144160 | gpu soa | 5 | 5.840 | 5.817 | 5.747 | 5.918 | 0.071 | 1.22 | 5.918, 5.811, 5.817, 5.747, 5.905 |
| all | gpu aos | 10 | 7.844 | 7.712 | 7.518 | 8.948 | 0.420 | 5.35 | |
| all | gpu soa | 10 | 5.866 | 5.895 | 5.747 | 5.922 | 0.061 | 1.05 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | xa-charpy-n2-6143602 | 1.371 | 1.330 | 1.306 to 1.536 | 1.318 to 1.447 |
| GPUs: AoS / SoA | xb-charpy-n2-exchange-6144160 | 1.303 | 1.308 | 1.270 to 1.338 | 1.288 to 1.319 |
| GPUs: AoS / SoA | all | 1.337 | 1.308 | 1.270 to 1.557 | 1.309 to 1.376 |
| cores AoS / GPUs AoS | xa-charpy-n2-6143602 | 16.23 | 16.67 | 14.65 to 16.95 | |
| cores AoS / GPUs SoA | xa-charpy-n2-6143602 | 22.25 | 22.16 | 22.14 to 22.51 | |
| cores SoA / cores AoS | xa-charpy-n2-6143602 | 1.37 | 1.37 | 1.37 to 1.37 | |

### Without r3-gpu-aos-byNODES-rep2 of xa-charpy-n2-6143602

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| xa-charpy-n2-6143602 | gpu aos | 4 | 7.860 | 7.811 | 7.735 | 8.083 | 0.159 | 2.02 | 7.865, 7.735, 8.083, 7.758 |
| xa-charpy-n2-6143602 | gpu soa | 5 | 5.893 | 5.916 | 5.825 | 5.922 | 0.041 | 0.69 | 5.917, 5.916, 5.922, 5.884, 5.825 |
| xa-charpy-n2-6143602 | cpu aos | 1 | 131.101 | - | - | - | - | - | 131.101 |
| xa-charpy-n2-6143602 | cpu soa | 1 | 179.481 | - | - | - | - | - | 179.481 |
| xb-charpy-n2-exchange-6144160 | gpu aos | 5 | 7.610 | 7.606 | 7.518 | 7.689 | 0.066 | 0.87 | 7.606, 7.657, 7.518, 7.582, 7.689 |
| xb-charpy-n2-exchange-6144160 | gpu soa | 5 | 5.840 | 5.817 | 5.747 | 5.918 | 0.071 | 1.22 | 5.918, 5.811, 5.817, 5.747, 5.905 |
| all | gpu aos | 9 | 7.721 | 7.689 | 7.518 | 8.083 | 0.170 | 2.21 | |
| all | gpu soa | 10 | 5.866 | 5.895 | 5.747 | 5.922 | 0.061 | 1.05 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | xa-charpy-n2-6143602 | 1.334 | 1.320 | 1.306 to 1.388 | 1.313 to 1.360 |
| GPUs: AoS / SoA | xb-charpy-n2-exchange-6144160 | 1.303 | 1.308 | 1.270 to 1.338 | 1.288 to 1.319 |
| GPUs: AoS / SoA | all | 1.316 | 1.304 | 1.270 to 1.406 | 1.304 to 1.330 |
| cores AoS / GPUs AoS | xa-charpy-n2-6143602 | 16.68 | 16.78 | 16.22 to 16.95 | |
| cores AoS / GPUs SoA | xa-charpy-n2-6143602 | 22.25 | 22.16 | 22.14 to 22.51 | |
| cores SoA / cores AoS | xa-charpy-n2-6143602 | 1.37 | 1.37 | 1.37 to 1.37 | |

