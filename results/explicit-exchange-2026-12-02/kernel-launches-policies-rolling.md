| trace | kernels | launches | mean (ms) | median | 10 % | 90 % | odd launches, mean | even launches, mean | odd / even |
|---|---|---|---|---|---|---|---|---|---|
| copies, SoA | behaviour | 1000 | 1.300 | 1.296 | 1.265 | 1.344 | 1.304 | 1.297 | 1.005 |
| copies, SoA | gradients | 1000 | 0.668 | 0.665 | 0.647 | 0.692 | 0.669 | 0.666 | 1.005 |
| copies, SoA | derivatives of the unknowns | 1000 | 0.899 | 0.896 | 0.875 | 0.931 | 0.898 | 0.901 | 0.996 |
| copies, SoA | inner forces | 1000 | 0.818 | 0.816 | 0.805 | 0.832 | 0.819 | 0.817 | 1.002 |
| copies, SoA | restriction transposed | 1001 | 0.941 | 0.916 | 0.907 | 1.017 | 0.939 | 0.944 | 0.994 |
| copies, SoA | restriction | 1000 | 0.118 | 0.118 | 0.111 | 0.123 | 0.118 | 0.118 | 1.002 |
| copies, SoA | copies of the update | 3000 | 0.405 | 0.406 | 0.346 | 0.456 | 0.405 | 0.404 | 1.004 |
| exchange, SoA | behaviour | 1000 | 1.378 | 1.374 | 1.322 | 1.437 | 1.379 | 1.376 | 1.003 |
| exchange, SoA | gradients | 1000 | 0.691 | 0.688 | 0.667 | 0.720 | 0.691 | 0.691 | 1.000 |
| exchange, SoA | derivatives of the unknowns | 1000 | 0.908 | 0.907 | 0.876 | 0.941 | 0.908 | 0.907 | 1.001 |
| exchange, SoA | inner forces | 1000 | 0.832 | 0.830 | 0.814 | 0.851 | 0.831 | 0.832 | 0.998 |
| exchange, SoA | restriction transposed | 1001 | 0.917 | 0.914 | 0.873 | 0.940 | 0.916 | 0.917 | 0.999 |
| exchange, SoA | restriction | 1000 | 0.113 | 0.112 | 0.109 | 0.120 | 0.113 | 0.113 | 1.003 |
| copies, AoS | behaviour | 1000 | 1.607 | 1.600 | 1.559 | 1.665 | 1.606 | 1.608 | 0.999 |
| copies, AoS | gradients | 1000 | 0.902 | 0.896 | 0.872 | 0.939 | 0.902 | 0.903 | 1.000 |
| copies, AoS | derivatives of the unknowns | 1000 | 2.173 | 2.171 | 2.102 | 2.242 | 2.167 | 2.179 | 0.995 |
| copies, AoS | inner forces | 1000 | 0.806 | 0.802 | 0.793 | 0.822 | 0.805 | 0.806 | 0.998 |
| copies, AoS | restriction transposed | 1001 | 1.007 | 1.070 | 0.907 | 1.078 | 1.009 | 1.005 | 1.005 |
| copies, AoS | restriction | 1000 | 0.123 | 0.122 | 0.115 | 0.132 | 0.123 | 0.123 | 0.996 |
| copies, AoS | copies of the update | 3000 | 0.449 | 0.441 | 0.384 | 0.523 | 0.449 | 0.449 | 0.999 |
| exchange, AoS | behaviour | 1000 | 1.606 | 1.605 | 1.575 | 1.639 | 1.606 | 1.606 | 1.000 |
| exchange, AoS | gradients | 1000 | 0.896 | 0.895 | 0.878 | 0.914 | 0.896 | 0.896 | 1.000 |
| exchange, AoS | derivatives of the unknowns | 1000 | 2.199 | 2.198 | 2.126 | 2.281 | 2.196 | 2.202 | 0.997 |
| exchange, AoS | inner forces | 1000 | 0.828 | 0.824 | 0.806 | 0.855 | 0.828 | 0.829 | 0.999 |
| exchange, AoS | restriction transposed | 1001 | 0.952 | 0.912 | 0.902 | 1.078 | 0.955 | 0.948 | 1.007 |
| exchange, AoS | restriction | 1000 | 0.118 | 0.117 | 0.111 | 0.124 | 0.118 | 0.118 | 1.000 |
