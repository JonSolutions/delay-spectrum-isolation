# Instruction to verifier traceability

| Contract requirement | Verifier coverage |
| --- | --- |
| One output row per degeneracy box, ordered and identified | schema checks and exact row count/id checks |
| Locate unique double root | sealed coordinate/root comparisons and direct singularity check |
| Distinguish EP2 from semisimple double root | exact kind/nullity plus independent singular-value checks |
| Right-nullspace projector | complex matrix comparison against generator truth |
| EP Jordan chain and gauge | direct `F x0`, `F x1 + Fz x0`, norm, phase, and orthogonality checks |
| Puiseux coefficient in each supplied direction | verifier rebuilds `Fu`, `Fv`, `Fz`, `Fzz`, obtains an independent left null vector by SVD, and evaluates the disclosed formula |
| Resolvent moments `M0` and `M1` | elementwise complex comparison with independent generated contour values |
| Continued local roots and monodromy | checkpoint-by-checkpoint root comparison in continued order plus exact permutation |
| Spectral-region root counts | exact count comparison at every input probe |
| Finite JSON and exact schema | schema validator rejects missing, extra, malformed, and nonfinite data |
| Determinism | same sealed case invoked twice and parsed JSON compared exactly |
| Runtime | each invocation is limited to 15 seconds |
