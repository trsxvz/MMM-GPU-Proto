| configuration | runs | loop | integration | assembly | solve | other | loop: smallest | largest |
|---|---|---|---|---|---|---|---|---|
| A | 3 | 34.44 | 6.96 | 3.92 | 23.53 | 0.04 | 33.69 | 35.46 |
| B | 3 | 32.65 | 7.02 | 4.10 | 21.49 | 0.04 | 32.12 | 32.97 |
| C | 3 | 33.25 | 7.29 | 4.10 | 21.81 | 0.05 | 32.72 | 34.31 |
| D | 3 | 32.64 | 7.21 | 4.07 | 21.30 | 0.06 | 32.58 | 32.68 |

configurations = ['A', 'B', 'C', 'D']
loop = {'A': 34.44, 'B': 32.65, 'C': 33.25, 'D': 32.64}
low = {'A': 33.69, 'B': 32.12, 'C': 32.72, 'D': 32.58}
high = {'A': 35.46, 'B': 32.97, 'C': 34.31, 'D': 32.68}
segments = {'A': {'integration': 6.96, 'assembly': 3.92, 'solve': 23.53, 'other': 0.04}, 'B': {'integration': 7.02, 'assembly': 4.1, 'solve': 21.49, 'other': 0.04}, 'C': {'integration': 7.29, 'assembly': 4.1, 'solve': 21.81, 'other': 0.05}, 'D': {'integration': 7.21, 'assembly': 4.07, 'solve': 21.3, 'other': 0.06}}
- A / B = 1.055 (1.028 to 1.086)
- C / B = 1.018 (0.993 to 1.051)
- D / B = 1.000 (0.990 to 1.016)
- B / A = 0.948 (0.921 to 0.973)
- C / A = 0.966 (0.934 to 0.998)
- D / A = 0.948 (0.921 to 0.968)
