# Delay Spectrum Isolation

## Difficulty

This task is built around a distinction that a scalar determinant test does not resolve. Both a defective EP2 and a semisimple double root satisfy `det(F)=0` and `d det(F)/dz=0`, but their eigenspace structure, local branch topology, resolvent pole structure, and perturbation expansions are different.

Each sealed instance contains one box of each type. The box only localizes the four-real-variable search. It does not reveal the double-root coordinates or classification. A solver that stops after locating a double root still lacks most of the graded output. It must recover the right-nullspace projector, form a gauge-fixed nonlinear Jordan chain when the root is defective, evaluate the square-root Puiseux coefficient, compute two contour resolvent moments, continue the local root pair around a closed parameter loop without re-sorting the branches, identify the monodromy permutation, and independently count all roots in a larger spectral rectangle at several other parameter points.

The shipped starter contains JSON parsing, complex-matrix decoding, and the characteristic matrix only. It contains no double-root search, determinant derivative, SVD classification, Jordan-chain solve, contour quadrature, root continuation, Puiseux calculation, or argument-principle implementation.

The numerical fixtures are seeded synthetic problems. Their difficulty comes from nonlinear spectral analysis and branch structure rather than input size. A correct reference invocation takes about two seconds in the authoring environment against a 15 second replay limit.

## Reference solution

The reference solves each degeneracy box as a nonlinear system in `(u,v,Re(z),Im(z))`. It uses deterministic multi-start root solving on the double-root equations, then classifies the converged matrix through its singular spectrum.

For an EP2 it computes a canonical right null vector and a bordered generalized-vector solve with the orthogonality gauge from the specification. It obtains the Puiseux coefficient from the disclosed solvability relation. The two resolvent moments are evaluated by periodic contour quadrature. Local loop roots are found and polished independently at each checkpoint, then matched to the preceding checkpoint so branch identity is carried around the loop instead of being reconstructed from geometric sorting. Root counts use phase winding of the determinant on the spectral rectangle boundary.

This implementation is intentionally generic. It does not use the latent block construction retained by the authoring generator.

## Verification

Ground truth is generated independently from the reference solver. The authoring generator constructs dense complex delay matrices by applying a random unitary similarity transform to latent blocks with known degeneracy parameters. One latent block contains a designed defective EP2. Two separate scalar nonlinear branches produce the semisimple double root. The transformation hides that block structure from the submitted solver while preserving the spectral facts used for goldens.

The verifier compares degeneracy coordinates, classification, nullspace projectors, resolvent moments, loop traces, monodromy, and argument-principle counts against those generated goldens. It does not trust the submitted Jordan or Puiseux values blindly. It reconstructs the characteristic matrix and its derivatives, checks the null and generalized-vector equations directly, checks the normalization and gauge, obtains an independent left null vector by SVD, and re-evaluates the Puiseux relation.

Reference-versus-generator calibration on the five sealed families gave maximum coordinate error below `1e-7`, projector disagreement near floating-point roundoff, resolvent-moment disagreement below `1e-8`, and local loop-root disagreement below `1e-7`. The published tolerances are therefore substantially wider than measured implementation disagreement while still rejecting materially wrong methods.

The verifier is a separate no-network image. Candidate execution is unprivileged and isolated. Sealed fixtures and reward files are root-only before candidate code runs. Candidate subprocesses use `no_new_privs`, start in private working directories, and are terminated by process group followed by a uid sweep.
