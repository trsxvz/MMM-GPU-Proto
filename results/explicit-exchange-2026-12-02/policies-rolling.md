| layout | build | runs kept | mean (ms) | median | smallest | largest | integrate, mean | values in the order of the runs (left out: in brackets) |
|---|---|---|---|---|---|---|---|---|
| aos | xc-rolling-n2-copies-6145512 | 3 | 9.486 | 9.486 | 9.485 | 9.488 | 5.812 | 9.488, 9.485, 9.486 |
| aos | xc-rolling-n2-exchange-6145512 | 3 | 8.107 | 8.119 | 8.078 | 8.125 | 5.830 | 8.125, 8.119, 8.078 |
| soa | xc-rolling-n2-copies-6145512 | 3 | 7.356 | 7.346 | 7.337 | 7.386 | 3.904 | 7.386, 7.337, 7.346 |
| soa | xc-rolling-n2-exchange-6145512 | 3 | 6.151 | 6.170 | 6.101 | 6.183 | 4.033 | 6.183, 6.101, 6.170 |

| layout | xc-rolling-n2-exchange-6145512 / xc-rolling-n2-copies-6145512: time per step, ratio of the means | bootstrap 95 % | ratio of the medians | integrate, ratio of the means | bootstrap 95 % |
|---|---|---|---|---|---|
| aos | 0.855 | 0.852 to 0.856 | 0.856 | 1.0031 | 0.9993 to 1.0067 |
| soa | 0.836 | 0.829 to 0.842 | 0.840 | 1.0330 | 1.0282 to 1.0391 |
