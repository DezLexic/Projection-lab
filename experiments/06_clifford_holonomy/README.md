# Experiment 06 — Clifford holonomy

## Assumption

**ESTABLISHED LORENTZ/CLIFFORD MATHEMATICS:** Explicitly add a real 4×4 Lorentz
vector/tetrad orientation state. Its noncommuting algebra is a supplied ingredient,
not a consequence derived from scalar phase or directional density.

**PROJECT-SPECIFIC DELTA-TAU INTERPRETATION:** An imposed toy map
`a_i=kappa*delta_tau_i` associates directional scalar differences with parameters
of those transformations. This mapping is not established physics and does not
identify delta_tau with proper time.

## Prediction

Scalar U(1) increments commute and their additive commutator loop is identity.
Non-collinear boosts do not commute; the group word
`H=Ux(a) Uy(b) Ux(-a) Uy(-b)` generally remains nonidentity despite zero signed
x/y totals. Its small-loop generator is `ab Jz`. General directions replace
`Jz` by `J(n1 cross n2)`. Ordinary vector orientation returns at 2pi.

## Standard result to compare against

**ESTABLISHED LORENTZ/CLIFFORD MATHEMATICS**

Coordinates `(t,x,y,z)`, metric `eta=diag(1,-1,-1,-1)`, `c=1`. Exact generators:

```text
Kx = [0 1 0 0]   Ky = [0 0 1 0]   Kz = [0 0 0 1]
     [1 0 0 0]        [0 0 0 0]        [0 0 0 0]
     [0 0 0 0]        [1 0 0 0]        [0 0 0 0]
     [0 0 0 0]        [0 0 0 0]        [1 0 0 0]

Jx = [0 0 0 0]   Jy = [0 0 0  0]  Jz = [0  0 0 0]
     [0 0 0 0]        [0 0 0 -1]       [0  0 1 0]
     [0 0 0 1]        [0 0 0  0]       [0 -1 0 0]
     [0 0 -1 0]       [0 1 0  0]       [0  0 0 0]
```

`Jx=[Ky,Kz]`, `Jy=[Kz,Kx]`, `Jz=[Kx,Ky]`. Thus
`[Ki,Kj]=epsilon_ijk Jk`, `[Ji,Jj]=-epsilon_ijk Jk`,
`[Ji,Kj]=-epsilon_ijk Kk`, with epsilon_xyz=+1. Positive Jz takes +x toward -y.

Finite transformations use `scipy.linalg.expm`. The independent boost benchmark is
`B00=cosh(a)`, `B0i=Bi0=sinh(a)n_i`,
`Bij=delta_ij+(cosh(a)-1)n_i*n_j`. For rotations use the independent Rodrigues
formula `I+sin(theta)J+(1-cos(theta))J²`.

BCH predicts

```text
log H(a,b) = ab Jz + (a²b/2) Ky - (ab²/2) Kx + O((|a|+|b|)^4)
log H(e,e) = e² Jz + e³(Ky-Kx)/2 + e⁴ Jz/3 + O(e⁵)
||H-I||_F ~ sqrt(2) e²
||(H-I)/e²-Jz||_F ~ e
```

This identifies known Lorentz/Wigner-type composition geometry. It does not
substitute a two-boost Wigner-angle formula for a four-factor word in a different
frame. All finite factors are independently checked by hyperbolic functions.

## What result would falsify this version of the idea

Metric, algebra, inverse, or independent benchmark failure invalidates numerical
calibration. Failure to retain a resolved order signal, failure of the expected
small-loop limit, or failure of arbitrary-direction cross-product agreement would
reject this implementation's proposed demonstration. A nonidentity 2pi rotation
would fail the vector-representation negative control.

No outcome here can establish the physical delta_tau map: it is imposed rather
than independently measured. Reproducing Lorentz mathematics gives no evidence
for additional physics beyond that mathematics.

## Why this experiment matters

Experiments 03–05 show retained amplitude and phase information. Experiment 06
shows what a separately introduced noncommuting state can retain about order
after scalar directional totals have been discarded. It also records the limit
of this extension: holonomy alone does not give spinor 4pi behavior.

## Method

1. Use the six explicit generators in `projection_lab.lorentz`, checking all 27
   KK/JJ/JK commutators and all six infinitesimal metric conditions.
2. Check finite elementary transformations at -1, -.2, 0, .01, .2, 1 against
   analytic formulas, inverses, determinant +1, and time orientation.
3. Sweep a and b independently over 31 log-spaced values in [.01,1]. Record
   scalar and matrix order differences, including separate zero/sign controls.
4. Measure loops on that equal-parameter sweep and the exact refinement list
   `.2,.1,.05,.02,.01`. Fit slopes at `.05,.02,.01`.
5. Project the principal `log(H)` onto all six generators by least squares of
   flattened matrices. The Frobenius Gram matrix is `2I`; `rcond=1e-12`.
   Audit the imaginary part, off-algebra residual, infinitesimal metric residual,
   and `expm(log(H))` reconstruction. Separately retain coefficients/residuals
   of unnormalized `H-I` and the requested normalized linear-generator error.
6. For finite loops decompose `H=B R`, where B is the rotation-free active boost
   carrying e0 to H e0. With `u=H[1:,0]`, `gamma=H[0,0]`,
   `Bspatial=I+u*u.T/(gamma+1)`. Then `R=B^-1 H` fixes e0. Save B's rapidity,
   R's matrix, right-handed z angle, orthogonality and reconstruction residuals.
7. Test 64 random direction pairs (NumPy seed 606), parallel/antiparallel and
   perpendicular controls. Project exact commutators and the rotation part of
   `log H/.01²`; save component vectors, magnitudes and unit-axis errors.
8. Compare four permutations of exactly the same signed-step multiset.
9. Measure `exp(theta Jz)` at 401 points from 0 to 4pi and explicitly at
   `0,pi,2pi,4pi`.

**Action convention:** Matrices act actively on columns. Printed words multiply
as written, so the rightmost factor acts first on a vector. Equivalently each
listed step updates a frame by right multiplication `F <- F U`. The words are
not silently interpreted as left-to-right active action on one fixed vector.
“Closed loop” means a group commutator word with zero signed scalar parameters;
it does not assert a closed spacetime trajectory or restoration of every vector.

**PROJECT INTERPRETATION / TOY MAPPING:** Use `kappa=1.5`, `d=.2`, giving `a=.3`.
Compare `S1=X Y X^-1 Y^-1`, `S2=Y X Y^-1 X^-1`,
`S3=X X^-1 Y Y^-1`, `S4=X Y Y^-1 X^-1`. Their x/y/z totals all vanish.

## Measurements

All matrix norms are Frobenius in fixed lab coordinates, not Lorentz-invariant
state distances. All parameters and coefficients here are dimensionless.
Parallel axes are undefined and recorded as null.

Predeclared checks: absolute numerical residual <1e-10; nonzero signal >1e-6;
fitted power error <.08; final normalized generator error <.015; leading Jz
relative error <.001; unit-axis error <1e-6. The same resolved classifications
are checked at 1e-12, 1e-10 and 1e-8, with corresponding least-squares cutoffs
and independent analytic-product recomputation. This varies diagnostics and
references, not arithmetic precision or a nonexistent expm tolerance option.

Each run saves strict JSON, 13 CSV tables, a report, six PNG/SVG figures,
conventions, thresholds, seed, software versions, Git state and source hashes.
Existing result artifacts are never overwritten. Run from the repository root:

```sh
python experiments/06_clifford_holonomy/experiment.py
python -m pytest
```

On Windows the existing environment can be used directly as
`.venv\Scripts\python.exe`. `--output-dir PATH` selects an absent or empty
destination; otherwise a fresh UTC run lives under
`results/06_clifford_holonomy/runs/`.

## Results

**PASS — known Lorentz/Clifford structure reproduced.** The
[retained report](../../results/06_clifford_holonomy/runs/20260908T233130_662828Z/report.md)
contains every numeric table, all six figures and answers A–G; the
[summary](../../results/06_clifford_holonomy/runs/20260908T233130_662828Z/summary.json)
records complete provenance.

| Measurement | Recorded result |
| --- | ---: |
| Maximum finite metric residual | 4.85473e-13 |
| Coordinate commutator/algebra residual | 0 |
| Scalar maximum order difference / loop error | 0 / 4.47545e-16 |
| Matrix order difference range | 1.41430e-4 to 2.33328 |
| Holonomy norm at e=.01 / e=1 | 1.41430e-4 / 2.47142 |
| Holonomy / boost / Jz-correction fitted powers | 2.000894 / 3.000383 / 4.000396 |
| Jz coefficient at e=.01 | 1.000033334e-4 |
| Kx, Ky coefficients at e=.01 | -5.000125e-7, +5.000125e-7 |
| Kz, Jx, Jy at the tested x-y loops | 0 |
| Normalized leading-generator error, e=.2 to .01 | .204899 to .0100006 |
| Arbitrary-direction coefficient-vector error | 2.54384e-16 maximum |
| S1/S2 distance at a=.3 | .267762951 |
| S3/S4 identity residuals | 2.24050e-16 / 1.16978e-16 |
| 2pi / 4pi return residual | 7.62205e-16 / 1.52441e-15 |

At e=1 the residual boost rapidity is .874463 and the right-handed z rotation
angle in `H=B R` is -1.361615 radians. Finite H is not a pure rotation.

## Interpretation

Replacing scalar phase/history with an explicitly noncommuting orientation state
allows sequences to retain information even when scalar directional totals vanish.
The small-loop retained generator is exactly the known Lorentz-algebra rotation
from non-collinear boost planes; arbitrary directions follow the cross product.

**Noncommuting Lorentz orientation and holonomy do NOT by themselves produce
spinor 4pi behavior in the vector representation.** Both 2pi and 4pi return.

## Status

Implemented and run: 27 experiment checks pass. Full repository suite: 201 tests
pass, including 23 new tests. All six figures visually inspected. Completed
experiment results and Experiment 07 remain untouched.

## Notes

There was no unexplained physical behavior. The expected cubic boost terms are
retained explicitly. Principal logarithms are audited within the tested range;
larger arbitrary loops require their own branch analysis. The initial pytest
attempt encountered a Windows temporary-directory permission error; a fresh
workspace-local `--basetemp` allowed the complete suite to pass.

A future Experiment 07 would need an explicit double cover
`Spin^+(1,3) ≅ SL(2,C) -> SO^+(1,3)`, kernel `{+1,-1}`, or its spatial restriction
`Spin(3) ≅ SU(2) -> SO(3)`, plus continuous path lifting from a selected initial
sheet and a representation on which the central -1 acts nontrivially.
See [John Baez on the Lorentz double cover](https://math.ucr.edu/home/baez/week196.html).
Lifted-vector equality and projective-ray equality must be distinguished; an
operational sign comparison requires a reference. These are additional supplied
ingredients, not implemented here and not a derivation of particle spin.

No conclusion is drawn about time causing rotation, physical boosts generated
by delta_tau, spin-1/2, electrons, 720-degree emergence, or Clifford algebra
emerging from the scalar model. This experiment stops at Experiment 06.
