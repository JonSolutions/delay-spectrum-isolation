# Ground-truth independence

The sealed numerical truth does not come from `solution/reference_solver.py`.

`authoring/provenance/generate_cases.py` constructs each matrix family from latent blocks before applying a dense unitary similarity transform. The latent construction retains the exact parameter coordinates and spectral root of one defective EP2 and one semisimple double root. Those retained values define the degeneracy truth.

The generator then computes invariant projectors, contour resolvent moments, local loop traces, monodromy, and spectral-region counts directly from the constructed matrices at the retained degeneracy coordinates. The reference solver receives only the serialized dense input and must recover those quantities without access to the latent block parameters.

The verifier never imports or executes the reference solution when establishing scientific expected values.
