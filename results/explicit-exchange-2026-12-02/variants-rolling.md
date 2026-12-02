| layout | build | runs kept | mean (ms) | median | smallest | largest | integrate, mean | values in the order of the runs (left out: in brackets) |
|---|---|---|---|---|---|---|---|---|
| aos | xb-rolling-n2-exchange-6144161 | 4 | 8.276 | 8.264 | 8.181 | 8.393 | 5.938 | 8.181, [8.841], 8.261, 8.267, 8.393 |
| aos | xb-rolling-n2-jacobians-6144161 | 4 | 8.291 | 8.293 | 8.212 | 8.365 | 5.930 | 8.365, 8.281, 8.212, 8.306, [9.187] |
| soa | xb-rolling-n2-exchange-6144161 | 4 | 6.350 | 6.354 | 6.269 | 6.426 | 4.120 | 6.269, 6.426, [7.004], 6.333, 6.374 |
| soa | xb-rolling-n2-jacobians-6144161 | 5 | 6.333 | 6.324 | 6.281 | 6.393 | 4.117 | 6.393, 6.299, 6.324, 6.281, 6.367 |

| layout | xb-rolling-n2-jacobians-6144161 / xb-rolling-n2-exchange-6144161: time per step, ratio of the means | bootstrap 95 % | ratio of the medians | integrate, ratio of the means | bootstrap 95 % |
|---|---|---|---|---|---|
| aos | 1.002 | 0.991 to 1.013 | 1.003 | 0.9986 | 0.9901 to 1.0067 |
| soa | 0.997 | 0.987 to 1.008 | 0.995 | 0.9993 | 0.9919 to 1.0068 |
