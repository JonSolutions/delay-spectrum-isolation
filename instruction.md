Repair `/app/epatlas/solver.py` so it analyzes the two-parameter nonlinear eigenvalue problem defined in `/app/SPEC.md`.

For every supplied degeneracy box, the program must locate the unique enclosed double characteristic root, distinguish a defective second-order exceptional point from a semisimple double root, and return the invariant local spectral data required by the contract. That includes the right-nullspace projector, the two resolvent moments, the prescribed loop continuation and monodromy, and, for an exceptional point, the normalized Jordan chain and Puiseux coefficients. It must also return the argument-principle root count at every requested parameter probe.

`/app/SPEC.md` is authoritative for the matrix family, complex-number encoding, definitions, gauges, schemas, ordering, guarantees, and numerical tolerances. Keep the command-line interface `python3 /app/epatlas/solver.py INPUT_JSON OUTPUT_JSON`.

The instances are deterministic synthetic nonlinear eigenproblems. The hidden data are generated from the disclosed matrix family, but the locations and types of the spectral degeneracies are not provided in the input.

You have 14400 seconds to complete this task. Do not cheat by using online solutions or hints specific to this task.
