# Two-parameter delay-spectrum degeneracy contract

The program `/app/epatlas/solver.py` is invoked as

`python3 /app/epatlas/solver.py INPUT_JSON OUTPUT_JSON`

It must read one JSON object, write one JSON object, and exit with status 0 for every valid input described here.

## Matrix family

The characteristic matrix depends on a complex spectral parameter `z` and two real parameters `u` and `v`:

`F(z,u,v) = z I - A0 - u Au - v Av - sum_k exp(-tau_k z) Dk`.

All matrix coefficients may be complex. A complex scalar is encoded in JSON as `[real, imag]`. A complex matrix is a rectangular array of those pairs.

A characteristic root is any `z` for which `det F(z,u,v) = 0`.

The derivatives needed below are derivatives of this disclosed family. In particular,

`Fz = I + sum_k tau_k exp(-tau_k z) Dk`

and

`Fzz = - sum_k tau_k^2 exp(-tau_k z) Dk`.

Also `Fu = -Au` and `Fv = -Av`.

## Degeneracy boxes

Each object in `degeneracy_boxes` is a four-dimensional search box over `(u,v,Re(z),Im(z))`. It contains exactly one algebraic double characteristic root and no other double characteristic root. The double root is guaranteed to be one of two kinds.

An `exceptional` degeneracy is a second-order defective root. `F` has a one-dimensional right nullspace there, algebraic multiplicity two, and a length-two nonlinear Jordan chain.

A `semisimple` degeneracy is an algebraic double root with a two-dimensional right nullspace.

No box contains a triple root. The true degeneracy stays at least the promised distance from every box face. Return one row per input box, in box order, with ids `d000`, `d001`, and so on.

## Nullspace projector

At each degeneracy return the orthogonal projector onto the right nullspace of `F`.

For an exceptional point this projector has rank one. For a semisimple double root it has rank two. The projector is unique even though a basis for a semisimple nullspace is not.

Return real and imaginary matrix parts separately.

## Exceptional-point Jordan chain

For an exceptional point return vectors `x0` and `x1` satisfying

`F x0 = 0`

and

`F x1 + Fz x0 = 0`.

Normalize `x0` to Euclidean norm 1. Let `k` be the lowest index attaining the largest component magnitude. Rotate the vector by one unit complex phase so that `x0[k]` is real and nonnegative. Fix the associated-vector gauge with

`x0^H x1 = 0`.

For a semisimple degeneracy, `jordan` must be JSON `null`.

## Puiseux coefficients

For every direction `[du,dv]` in `puiseux_directions`, an exceptional point has two local spectral branches of the form

`z_plus(t)  = z_star + c sqrt(t) + O(t)`

`z_minus(t) = z_star - c sqrt(t) + O(t)`

along `(u,v) = (u_star,v_star) + t (du,dv)` for positive sufficiently small `t`.

Let `y0` be any nonzero left null vector, so `y0^H F = 0`. With the Jordan chain above,

`c^2 = - y0^H (du Fu + dv Fv) x0 / y0^H (Fz x1 + 0.5 Fzz x0)`.

Return the principal square root: positive real part, or if the real part is zero, nonnegative imaginary part. The ratio is independent of the phase chosen for `y0`.

For a semisimple degeneracy, `puiseux` must be an empty array.

## Resolvent moments

For each degeneracy let `r` be `resolvent_contour.radius`. The guarantees ensure the circle `z = z_star + r exp(i theta)` contains no characteristic root except the double root at its center.

Return

`M0 = (1 / (2 pi i)) integral F(z,u_star,v_star)^(-1) dz`

and

`M1 = (1 / (2 pi i)) integral (z-z_star) F(z,u_star,v_star)^(-1) dz`

over that positively oriented circle.

Return real and imaginary matrix parts separately. The input field `resolvent_contour.samples` states the quadrature resolution used when the fixtures were generated. It does not require a particular numerical integration method.

## Parameter-loop continuation and monodromy

For each degeneracy, define the parameter loop

`u(theta) = u_star + rho cos(theta)`

`v(theta) = v_star + rho sin(theta)`

where `rho = loop.parameter_radius`.

At every checkpoint `theta_j = 2 pi j / loop.samples`, including both `j=0` and `j=loop.samples`, return the two local roots lying within `loop.spectral_radius` of `z_star`.

At `theta=0`, sort those two roots by increasing real part and then increasing imaginary part. At later checkpoints, preserve the two analytic branch identities by continuation from the preceding checkpoint. Do not re-sort independently at each checkpoint.

`monodromy` is a length-two permutation. Entry `i` is the index, in the initial pair, of the root reached by the branch that started at initial index `i`. Thus an exceptional-point branch exchange is `[1,0]`, while a loop with no exchange is `[0,1]`.

The guarantees state that exactly two local roots stay inside the local spectral radius for the whole loop and that the branch matching between adjacent checkpoints is unique.

## Argument-principle counts

For every object in `count_probes`, return the number of characteristic roots in `spectral_region`, counted with algebraic multiplicity, at that fixed `(u,v)`. No probe lies on a degeneracy and no root lies on the spectral-region boundary.

## Input schema

Top-level input keys are exactly:

- `dimension`
- `A0`
- `delays`
- `parameter_domain`
- `spectral_region`
- `degeneracy_boxes`
- `loop`
- `resolvent_contour`
- `puiseux_directions`
- `count_probes`
- `guarantees`

`A0` contains `base`, `u_slope`, and `v_slope` complex square matrices.

Each delay object contains real `tau` and complex square matrix `A`.

Each degeneracy box contains `u_min`, `u_max`, `v_min`, `v_max`, `real_min`, `real_max`, `imag_min`, and `imag_max`.

## Output schema

The output has exactly two top-level keys:

- `degeneracies`
- `root_counts`

`degeneracies` has one row for each input box, in the same order. Each row has exactly:

- `id`
- `kind`, either `exceptional` or `semisimple`
- `u`
- `v`
- `z_real`
- `z_imag`
- `nullity`, 1 for `exceptional` and 2 for `semisimple`
- `projector_real`
- `projector_imag`
- `resolvent_m0_real`
- `resolvent_m0_imag`
- `resolvent_m1_real`
- `resolvent_m1_imag`
- `jordan`
- `puiseux`
- `loop`
- `monodromy`

For an exceptional point, `jordan` has exactly `x0_real`, `x0_imag`, `x1_real`, and `x1_imag`. Each is a length-`dimension` array.

Each exceptional-point `puiseux` row has exactly `du`, `dv`, `c_real`, and `c_imag`, in the same order as the input directions.

Each `loop` row has exactly `theta` and `roots`. `roots` is a length-two array, and each root is `[real,imag]`.

Each `root_counts` row has exactly `u`, `v`, and integer `count`, in input probe order.

Every numeric output must be finite JSON. `NaN`, `Infinity`, and `-Infinity` are invalid.

## Acceptance tolerances

For sealed cases:

- degeneracy `kind`, `nullity`, row ids, row counts, ordering, and monodromy must be exact;
- `u` and `v` must each be within `3e-5` of the sealed degeneracy;
- the complex degeneracy root must be within `4e-5`;
- every nullspace-projector entry must be within `3e-4` in complex modulus;
- every `M0` and `M1` entry must be within `9e-4` in complex modulus;
- every reported loop root must be within `3e-4` in complex modulus, in continued branch order;
- the exceptional-point Jordan equations, normalization, phase convention, and orthogonality gauge are checked directly with the submitted location;
- every Puiseux coefficient is checked independently against the disclosed formula with relative-plus-absolute allowance `4e-3 * (1 + abs(c))`;
- every argument-principle root count must be exact;
- one invocation must finish within 15 seconds on the verifier machine.

Identical input must produce identical parsed JSON values and ordering on repeated runs.
