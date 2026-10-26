# Originality review

Central abstraction: classify and characterize algebraic double roots of a two-parameter holomorphic delay operator, including defective versus semisimple structure and branch monodromy.

Primary invariant: two points satisfying the same scalar double-root equations can have different nullity, generalized eigenspace structure, resolvent pole order, and loop permutation. The solver must preserve those distinctions consistently across several independently checked outputs.

Expected weak-solver failure: stop after solving `det(F)=0` and `d det(F)/dz=0`, or independently sort local roots at every loop checkpoint. Both approaches miss the structural classification and branch topology.

Reference algorithm: four-real-variable nonlinear solves, SVD classification, bordered Jordan solve, contour resolvent quadrature, local branch continuation, and argument-principle counting.

Verifier strategy: generator-retained latent degeneracy truth plus direct matrix-equation checks for Jordan and Puiseux quantities.

The task was compared against the project's previous engineering and scientific-computing work by abstraction, invariant, starter architecture, I/O schema, reference method, verifier method, and failure mode. It does not reuse mesh remapping, dynamic allocation, graph reconstruction, causal-policy auditing, or hardware synchronization as its computational core. It also differs from simple-root spectral continuation: here the crux is classification and local topology at algebraic double roots, with generalized eigenspaces, Puiseux splitting, contour resolvent moments, and monodromy.

Swap-test result: an implementation for the previous task families cannot satisfy this contract by changing domain nouns, filenames, or constants. The required mathematical objects and verifier invariants are different.
