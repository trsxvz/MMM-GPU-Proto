| computation | code | processes | runs | per step (ms) | smallest | largest | first step (s) | loop (s) | launch (s) | launch - loop (s) | steps | ‖u‖ | deflection (m) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| manta | manta | 96 | 1 | 172.1 | 172.1 | 172.1 | 0.672 | 52.12 | 92.28 | 40.2 | 300 | 0 | 0 |
| cores-same | prototype-cpu | 96 | 1 | 28.75 | 28.75 | 28.75 | 0.061 | 8.657 | 150.2 | 142 | 300 | 0 | 0 |
| cores | prototype-cpu | 96 | 1 | 30.33 | 30.33 | 30.33 | 0.064 | 9.133 | 74.2 | 65.1 | 300 | 0 | 0 |
| gpu | prototype-gpu | 4 | 1 | 2.045 | 2.045 | 2.045 | 0.081 | 0.693 | 12.03 | 11.3 | 300 | 0 | 0 |

Ratios of the times per step (line / column):

| | manta | cores-same | cores | gpu |
|---|---|---|---|---|
| manta | 1 | 5.98 | 5.67 | 84.1 |
| cores-same | 0.167 | 1 | 0.948 | 14.1 |
| cores | 0.176 | 1.06 | 1 | 14.8 |
| gpu | 0.0119 | 0.0711 | 0.0674 | 1 |

Time per step between two steps (ms):

| computation | runs | 50 to 300 |
|---|---|---|

Sections of the step of the prototype (ms per step, mean over the processes):

| computation | predict | setup | integrate | residual | accelerations | constraints_time | correct | update | sum |
|---|---|---|---|---|---|---|---|---|---|
| cores-same | 0.01739 | 0.06187 | 23.14 | 5.401 | 0.04225 | 0.07929 | 0.03354 | 0.06679 | 28.84 |
| cores | 0.01753 | 0.06541 | 23.93 | 6.196 | 0.0418 | 0.08365 | 0.03479 | 0.06474 | 30.43 |
| gpu | 0.02926 | 0.01241 | 1.452 | 0.6842 | 0.01961 | 0.06791 | 0.02095 | 0.01743 | 2.304 |
