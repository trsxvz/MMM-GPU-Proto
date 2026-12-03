| computation | code | processes | runs | per step (ms) | smallest | largest | first step (s) | loop (s) | launch (s) | launch - loop (s) | steps | ‖u‖ | deflection (m) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| manta | manta | 192 | 1 | 818.5 | 818.5 | 818.5 | 1.66 | 819.3 | 1158 | 339 | 1000 | 0.0003843158215 | -5.226803908e-06 |
| cores-same | prototype-cpu | 192 | 2 | 129.5 | 121.4 | 137.6 | 0.218 | 137.7, 121.5 | 284, 274.1 | 146, 153 | 1000 | 0.0003843158215 | -5.226803908e-06 |
| gpu | prototype-gpu | 8 | 2 | 5.951 | 5.809 | 6.093 | 0.403 | 6.215, 6.482 | 22.86, 22.89 | 16.6, 16.4 | 1000 | 0.0003843158215 | -5.226803908e-06 |
| cores-same-windows | prototype-cpu | 192 | 1 | 126.7 | 126.7 | 126.7 | 0.222 | 126.8 | 199.3 | 72.5 | 1000 | 0.0003843158215 | -5.226803908e-06 |
| gpu-windows | prototype-gpu | 8 | 1 | 5.795 | 5.795 | 5.795 | 0.387 | 6.179 | 22.33 | 16.1 | 1000 | 0.0003843158215 | -5.226803908e-06 |

Ratios of the times per step (line / column):

| | manta | cores-same | gpu |
|---|---|---|---|
| manta | 1 | 6.32 | 138 |
| cores-same | 0.158 | 1 | 21.8 |
| gpu | 0.00727 | 0.046 | 1 |

Time per step between two steps (ms):

| computation | runs | 50 to 600 | 700 to 1000 | 50 to 1000 |
|---|---|---|---|---|
| manta | 1 | 789.8 | 870.4 | 820 |
| cores-same-windows | 1 | 122.3 | 137.5 | 127 |
| gpu-windows | 1 | 5.67 | 6.082 | 5.801 |

Sections of the step of the prototype (ms per step, mean over the processes):

| computation | predict | setup | integrate | residual | accelerations | constraints_time | correct | update | sum |
|---|---|---|---|---|---|---|---|---|---|
| cores-same | 0.2381 | 0.2426 | 96.45 | 31.44 | 0.2822 | 0.3588 | 0.201 | 0.3621 | 129.6 |
| gpu | 0.05811 | 0.03507 | 3.81 | 2.16 | 0.03731 | 0.1688 | 0.04452 | 0.02951 | 6.343 |
| cores-same-windows | 0.2196 | 0.2456 | 96.95 | 28.24 | 0.2592 | 0.3695 | 0.1787 | 0.3441 | 126.8 |
| gpu-windows | 0.05841 | 0.02849 | 3.793 | 2.096 | 0.03744 | 0.08833 | 0.04053 | 0.03003 | 6.172 |
