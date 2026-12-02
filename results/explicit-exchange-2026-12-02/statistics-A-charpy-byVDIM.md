### All the runs

| allocation | group | runs | mean (ms) | median | smallest | largest | standard deviation | % of the mean | values in the order of the runs |
|---|---|---|---|---|---|---|---|---|---|
| xa-charpy-n2-6143602 | gpu aos | 5 | 7.793 | 7.797 | 7.740 | 7.838 | 0.037 | 0.47 | 7.812, 7.740, 7.797, 7.838, 7.776 |
| xa-charpy-n2-6143602 | gpu soa | 5 | 5.970 | 5.906 | 5.872 | 6.231 | 0.148 | 2.48 | 5.872, 5.897, 5.943, 6.231, 5.906 |
| xa-charpy-n2-6143602 | cpu aos | 1 | 130.884 | - | - | - | - | - | 130.884 |
| xa-charpy-n2-6143602 | cpu soa | 1 | 183.102 | - | - | - | - | - | 183.102 |
| all | gpu aos | 5 | 7.793 | 7.797 | 7.740 | 7.838 | 0.037 | 0.47 | |
| all | gpu soa | 5 | 5.970 | 5.906 | 5.872 | 6.231 | 0.148 | 2.48 | |

| ratio | allocation | ratio of the means | ratio of the medians | extreme runs | bootstrap 95 % |
|---|---|---|---|---|---|
| GPUs: AoS / SoA | xa-charpy-n2-6143602 | 1.305 | 1.320 | 1.242 to 1.335 | 1.276 to 1.325 |
| GPUs: AoS / SoA | all | 1.305 | 1.320 | 1.242 to 1.335 | 1.276 to 1.325 |
| cores AoS / GPUs AoS | xa-charpy-n2-6143602 | 16.80 | 16.79 | 16.70 to 16.91 | |
| cores AoS / GPUs SoA | xa-charpy-n2-6143602 | 21.92 | 22.16 | 21.00 to 22.29 | |
| cores SoA / cores AoS | xa-charpy-n2-6143602 | 1.40 | 1.40 | 1.40 to 1.40 | |

