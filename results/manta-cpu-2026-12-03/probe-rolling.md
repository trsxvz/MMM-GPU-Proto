| computation | code | processes | runs | per step (ms) | smallest | largest | first step (s) | loop (s) | launch (s) | launch - loop (s) | steps | ‖u‖ | deflection (m) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| manta | manta | 96 | 0 of 1 (status 143) | | | | | | | | | | |
| manta-same | manta | 96 | 0 of 1 (status 143) | | | | | | | | | | |
| cores-same | prototype-cpu | 96 | 1 | 28.44 | 28.44 | 28.44 | 0.068 | 8.571 | 150.9 | 142 | 300 | 3.048752893 |  |

Time per step between two steps (ms):

| computation | runs | 10 to 50 |
|---|---|---|

Sections of the step of the prototype (ms per step, mean over the processes):

| computation | predict | setup | integrate | residual | accelerations | constraints_time | correct | update | sum |
|---|---|---|---|---|---|---|---|---|---|
| cores-same | 0.01425 | 0.06408 | 21.78 | 6.439 | 0.03968 | 0.1274 | 0.02759 | 0.06226 | 28.55 |
