| layout | build | runs kept | mean (ms) | median | smallest | largest | integrate, mean | values in the order of the runs (left out: in brackets) |
|---|---|---|---|---|---|---|---|---|
| aos | xb-charpy-n2-exchange-6144160 | 5 | 7.610 | 7.606 | 7.518 | 7.689 | 5.514 | 7.606, 7.657, 7.518, 7.582, 7.689 |
| aos | xb-charpy-n2-jacobians-6144160 | 4 | 7.697 | 7.673 | 7.613 | 7.828 | 5.534 | 7.663, [8.031], 7.613, 7.682, 7.828 |
| soa | xb-charpy-n2-exchange-6144160 | 5 | 5.840 | 5.817 | 5.747 | 5.918 | 3.814 | 5.918, 5.811, 5.817, 5.747, 5.905 |
| soa | xb-charpy-n2-jacobians-6144160 | 4 | 5.814 | 5.826 | 5.747 | 5.856 | 3.779 | 5.829, 5.747, 5.824, 5.856, [6.357] |

| layout | xb-charpy-n2-jacobians-6144160 / xb-charpy-n2-exchange-6144160: time per step, ratio of the means | bootstrap 95 % | ratio of the medians | integrate, ratio of the means | bootstrap 95 % |
|---|---|---|---|---|---|
| aos | 1.011 | 1.000 to 1.024 | 1.009 | 1.0036 | 0.9973 to 1.0098 |
| soa | 0.996 | 0.984 to 1.007 | 1.002 | 0.9909 | 0.9732 to 1.0032 |
