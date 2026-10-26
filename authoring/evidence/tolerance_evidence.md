# Tolerance calibration

The optimized reference was executed independently against all five sealed families and compared with the generator-retained truth.

Maximum observed disagreement:

| Quantity | Maximum observed |
| --- | ---: |
| `u` | 8.54e-8 |
| `v` | 6.82e-8 |
| degeneracy root modulus | 2.95e-8 |
| nullspace projector entry | 4.76e-16 |
| `M0` entry | 3.64e-10 |
| `M1` entry | 9.37e-9 |
| continued loop root modulus | 4.48e-8 |

Published verifier tolerances are deliberately wider: `3e-5` for each parameter coordinate, `4e-5` for the degeneracy root, `3e-4` for the projector, `9e-4` for each resolvent moment, and `3e-4` for loop roots.

Jordan equations and Puiseux coefficients are checked directly from the candidate's submitted location rather than by requiring byte-level agreement with a single implementation. This avoids grading harmless differences in singular-vector phase or generalized-vector construction.
