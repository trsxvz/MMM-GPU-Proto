| trace | kernels | launches | mean (ms) | median | 10 % | 90 % | odd launches, mean | even launches, mean | odd / even |
|---|---|---|---|---|---|---|---|---|---|
| copies, SoA | behaviour | 1000 | 1.119 | 1.117 | 1.099 | 1.143 | 1.119 | 1.118 | 1.001 |
| copies, SoA | gradients | 1000 | 0.616 | 0.615 | 0.598 | 0.634 | 0.617 | 0.615 | 1.003 |
| copies, SoA | derivatives of the unknowns | 1000 | 0.954 | 0.952 | 0.912 | 0.998 | 0.954 | 0.955 | 1.000 |
| copies, SoA | inner forces | 1000 | 0.803 | 0.799 | 0.791 | 0.825 | 0.803 | 0.803 | 1.000 |
| copies, SoA | restriction transposed | 1001 | 0.929 | 0.943 | 0.897 | 0.953 | 0.929 | 0.929 | 1.000 |
| copies, SoA | restriction | 1000 | 0.115 | 0.115 | 0.112 | 0.117 | 0.115 | 0.115 | 1.001 |
| copies, SoA | copies of the update | 3000 | 0.375 | 0.384 | 0.320 | 0.418 | 0.375 | 0.375 | 1.000 |
| exchange, SoA | behaviour | 1000 | 1.166 | 1.162 | 1.138 | 1.198 | 1.165 | 1.166 | 0.999 |
| exchange, SoA | gradients | 1000 | 0.651 | 0.647 | 0.628 | 0.681 | 0.651 | 0.652 | 0.999 |
| exchange, SoA | derivatives of the unknowns | 1000 | 0.912 | 0.920 | 0.863 | 0.943 | 0.912 | 0.912 | 1.000 |
| exchange, SoA | inner forces | 1000 | 0.805 | 0.802 | 0.792 | 0.828 | 0.805 | 0.806 | 0.999 |
| exchange, SoA | restriction transposed | 1001 | 0.911 | 0.901 | 0.896 | 0.946 | 0.912 | 0.911 | 1.001 |
| exchange, SoA | restriction | 1000 | 0.113 | 0.114 | 0.111 | 0.115 | 0.113 | 0.113 | 1.002 |
| copies, AoS | behaviour | 1000 | 1.672 | 1.672 | 1.632 | 1.713 | 1.674 | 1.669 | 1.003 |
| copies, AoS | gradients | 1000 | 0.939 | 0.944 | 0.903 | 0.966 | 0.939 | 0.940 | 0.999 |
| copies, AoS | derivatives of the unknowns | 1000 | 1.980 | 1.969 | 1.922 | 2.052 | 1.978 | 1.981 | 0.999 |
| copies, AoS | inner forces | 1000 | 0.796 | 0.796 | 0.791 | 0.802 | 0.796 | 0.796 | 1.000 |
| copies, AoS | restriction transposed | 1001 | 0.951 | 0.948 | 0.942 | 0.953 | 0.951 | 0.950 | 1.001 |
| copies, AoS | restriction | 1000 | 0.115 | 0.115 | 0.113 | 0.117 | 0.115 | 0.115 | 1.000 |
| copies, AoS | copies of the update | 3000 | 0.394 | 0.402 | 0.327 | 0.443 | 0.394 | 0.394 | 1.001 |
| exchange, AoS | behaviour | 1000 | 1.579 | 1.585 | 1.521 | 1.635 | 1.579 | 1.580 | 1.000 |
| exchange, AoS | gradients | 1000 | 0.860 | 0.859 | 0.850 | 0.870 | 0.860 | 0.860 | 1.000 |
| exchange, AoS | derivatives of the unknowns | 1000 | 2.071 | 2.063 | 2.011 | 2.144 | 2.073 | 2.070 | 1.001 |
| exchange, AoS | inner forces | 1000 | 0.804 | 0.799 | 0.791 | 0.827 | 0.804 | 0.804 | 1.000 |
| exchange, AoS | restriction transposed | 1001 | 0.947 | 0.948 | 0.941 | 0.953 | 0.947 | 0.947 | 0.999 |
| exchange, AoS | restriction | 1000 | 0.117 | 0.114 | 0.113 | 0.121 | 0.117 | 0.117 | 0.999 |
