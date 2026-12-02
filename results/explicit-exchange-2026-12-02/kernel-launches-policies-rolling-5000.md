| trace | kernels | launches | mean (ms) | median | 10 % | 90 % | odd launches, mean | even launches, mean | odd / even |
|---|---|---|---|---|---|---|---|---|---|
| copies, SoA | behaviour | 5000 | 1.318 | 1.316 | 1.288 | 1.349 | 1.319 | 1.317 | 1.001 |
| copies, SoA | gradients | 5000 | 0.682 | 0.681 | 0.662 | 0.703 | 0.682 | 0.682 | 1.000 |
| copies, SoA | derivatives of the unknowns | 5000 | 0.907 | 0.900 | 0.888 | 0.939 | 0.907 | 0.907 | 1.000 |
| copies, SoA | inner forces | 5000 | 0.843 | 0.834 | 0.820 | 0.876 | 0.843 | 0.843 | 1.000 |
| copies, SoA | restriction transposed | 5001 | 0.999 | 0.998 | 0.910 | 1.080 | 0.999 | 0.999 | 1.000 |
| copies, SoA | restriction | 5000 | 0.121 | 0.121 | 0.115 | 0.127 | 0.121 | 0.121 | 1.001 |
| copies, SoA | copies of the update | 15000 | 0.421 | 0.416 | 0.363 | 0.485 | 0.421 | 0.421 | 1.001 |
| exchange, SoA | behaviour | 5000 | 1.440 | 1.441 | 1.363 | 1.512 | 1.439 | 1.440 | 0.999 |
| exchange, SoA | gradients | 5000 | 0.728 | 0.727 | 0.692 | 0.764 | 0.727 | 0.729 | 0.998 |
| exchange, SoA | derivatives of the unknowns | 5000 | 0.933 | 0.936 | 0.892 | 0.967 | 0.933 | 0.933 | 1.000 |
| exchange, SoA | inner forces | 5000 | 0.849 | 0.847 | 0.825 | 0.875 | 0.848 | 0.849 | 0.998 |
| exchange, SoA | restriction transposed | 5001 | 0.973 | 0.957 | 0.909 | 1.072 | 0.973 | 0.973 | 1.000 |
| exchange, SoA | restriction | 5000 | 0.121 | 0.121 | 0.112 | 0.124 | 0.121 | 0.121 | 1.001 |
| copies, AoS | behaviour | 5000 | 1.642 | 1.638 | 1.586 | 1.704 | 1.642 | 1.643 | 0.999 |
| copies, AoS | gradients | 5000 | 0.950 | 0.950 | 0.920 | 0.978 | 0.949 | 0.950 | 0.999 |
| copies, AoS | derivatives of the unknowns | 5000 | 2.281 | 2.277 | 2.226 | 2.339 | 2.284 | 2.277 | 1.003 |
| copies, AoS | inner forces | 5000 | 0.821 | 0.812 | 0.801 | 0.866 | 0.821 | 0.821 | 1.001 |
| copies, AoS | restriction transposed | 5001 | 0.989 | 0.993 | 0.914 | 1.073 | 0.989 | 0.990 | 0.999 |
| copies, AoS | restriction | 5000 | 0.133 | 0.132 | 0.122 | 0.145 | 0.133 | 0.133 | 0.998 |
| copies, AoS | copies of the update | 15000 | 0.522 | 0.528 | 0.448 | 0.596 | 0.522 | 0.522 | 0.999 |
| exchange, AoS | behaviour | 5000 | 1.652 | 1.652 | 1.617 | 1.686 | 1.652 | 1.651 | 1.001 |
| exchange, AoS | gradients | 5000 | 0.926 | 0.925 | 0.906 | 0.948 | 0.925 | 0.926 | 0.999 |
| exchange, AoS | derivatives of the unknowns | 5000 | 2.322 | 2.329 | 2.222 | 2.410 | 2.324 | 2.319 | 1.002 |
| exchange, AoS | inner forces | 5000 | 0.842 | 0.849 | 0.814 | 0.864 | 0.842 | 0.843 | 1.000 |
| exchange, AoS | restriction transposed | 5001 | 1.050 | 1.076 | 0.915 | 1.084 | 1.049 | 1.050 | 1.000 |
| exchange, AoS | restriction | 5000 | 0.126 | 0.122 | 0.117 | 0.149 | 0.126 | 0.126 | 1.003 |

| trace | kernels | window 1 | window 2 | window 3 | window 4 | window 5 | window 6 | window 7 | window 8 | window 9 | window 10 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| copies, SoA | behaviour | 1.318 | 1.330 | 1.321 | 1.320 | 1.315 | 1.316 | 1.316 | 1.312 | 1.313 | 1.319 |
| copies, SoA | gradients | 0.680 | 0.687 | 0.685 | 0.683 | 0.677 | 0.681 | 0.681 | 0.679 | 0.681 | 0.686 |
| copies, SoA | derivatives of the unknowns | 0.902 | 0.896 | 0.897 | 0.908 | 0.918 | 0.918 | 0.914 | 0.908 | 0.904 | 0.900 |
| copies, SoA | inner forces | 0.834 | 0.843 | 0.853 | 0.844 | 0.827 | 0.831 | 0.842 | 0.849 | 0.854 | 0.857 |
| copies, SoA | restriction transposed | 0.949 | 0.989 | 1.013 | 1.009 | 0.989 | 0.986 | 1.000 | 1.003 | 1.016 | 1.034 |
| copies, SoA | restriction | 0.120 | 0.122 | 0.122 | 0.121 | 0.120 | 0.121 | 0.121 | 0.121 | 0.122 | 0.122 |
| copies, SoA | copies of the update | 1.242 | 1.275 | 1.271 | 1.256 | 1.253 | 1.259 | 1.269 | 1.268 | 1.271 | 1.267 |
| copies, SoA | all these kernels | 6.045 | 6.142 | 6.162 | 6.141 | 6.099 | 6.112 | 6.143 | 6.140 | 6.160 | 6.184 |
| exchange, SoA | behaviour | 1.404 | 1.446 | 1.432 | 1.441 | 1.443 | 1.444 | 1.451 | 1.447 | 1.451 | 1.438 |
| exchange, SoA | gradients | 0.708 | 0.721 | 0.724 | 0.730 | 0.733 | 0.732 | 0.734 | 0.732 | 0.734 | 0.731 |
| exchange, SoA | derivatives of the unknowns | 0.911 | 0.919 | 0.924 | 0.928 | 0.935 | 0.941 | 0.944 | 0.948 | 0.946 | 0.935 |
| exchange, SoA | inner forces | 0.845 | 0.850 | 0.846 | 0.848 | 0.848 | 0.850 | 0.852 | 0.851 | 0.851 | 0.847 |
| exchange, SoA | restriction transposed | 0.917 | 0.933 | 0.979 | 0.990 | 1.001 | 0.996 | 0.992 | 0.981 | 0.972 | 0.972 |
| exchange, SoA | restriction | 0.115 | 0.117 | 0.117 | 0.120 | 0.122 | 0.124 | 0.125 | 0.124 | 0.122 | 0.120 |
| exchange, SoA | all these kernels | 4.900 | 4.986 | 5.023 | 5.058 | 5.083 | 5.087 | 5.099 | 5.083 | 5.076 | 5.043 |
| copies, AoS | behaviour | 1.617 | 1.637 | 1.642 | 1.641 | 1.643 | 1.648 | 1.647 | 1.651 | 1.649 | 1.650 |
| copies, AoS | gradients | 0.934 | 0.943 | 0.946 | 0.948 | 0.954 | 0.955 | 0.954 | 0.953 | 0.956 | 0.956 |
| copies, AoS | derivatives of the unknowns | 2.283 | 2.283 | 2.284 | 2.287 | 2.283 | 2.283 | 2.285 | 2.272 | 2.274 | 2.271 |
| copies, AoS | inner forces | 0.825 | 0.816 | 0.818 | 0.822 | 0.823 | 0.818 | 0.817 | 0.823 | 0.824 | 0.821 |
| copies, AoS | restriction transposed | 0.951 | 0.993 | 0.994 | 0.990 | 0.987 | 0.997 | 1.005 | 0.997 | 0.986 | 0.992 |
| copies, AoS | restriction | 0.132 | 0.133 | 0.134 | 0.133 | 0.133 | 0.132 | 0.133 | 0.133 | 0.133 | 0.133 |
| copies, AoS | copies of the update | 1.520 | 1.572 | 1.578 | 1.577 | 1.568 | 1.569 | 1.572 | 1.569 | 1.566 | 1.565 |
| copies, AoS | all these kernels | 8.262 | 8.377 | 8.396 | 8.397 | 8.391 | 8.402 | 8.412 | 8.399 | 8.389 | 8.388 |
| exchange, AoS | behaviour | 1.631 | 1.647 | 1.653 | 1.656 | 1.650 | 1.653 | 1.658 | 1.659 | 1.654 | 1.655 |
| exchange, AoS | gradients | 0.917 | 0.923 | 0.926 | 0.928 | 0.925 | 0.925 | 0.927 | 0.929 | 0.929 | 0.930 |
| exchange, AoS | derivatives of the unknowns | 2.287 | 2.316 | 2.319 | 2.319 | 2.322 | 2.332 | 2.343 | 2.333 | 2.323 | 2.323 |
| exchange, AoS | inner forces | 0.831 | 0.838 | 0.843 | 0.846 | 0.844 | 0.843 | 0.846 | 0.845 | 0.844 | 0.843 |
| exchange, AoS | restriction transposed | 0.983 | 1.019 | 1.057 | 1.063 | 1.062 | 1.064 | 1.067 | 1.065 | 1.060 | 1.057 |
| exchange, AoS | restriction | 0.122 | 0.125 | 0.126 | 0.126 | 0.125 | 0.126 | 0.129 | 0.129 | 0.126 | 0.125 |
| exchange, AoS | all these kernels | 6.772 | 6.868 | 6.924 | 6.938 | 6.928 | 6.942 | 6.971 | 6.961 | 6.936 | 6.933 |
