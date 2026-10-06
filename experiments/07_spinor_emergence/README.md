# Experiment 07 — Spinor Lift and the Double Cover

## Assumption

**ESTABLISHED SPIN-GROUP MATHEMATICS:** Deliberately introduce the standard
`Spin⁺(1,3) ≅ SL(2,C)` double cover of `SO⁺(1,3)`. Its rotation subgroup is
`SU(2) → SO(3)`. The Pauli matrices are a convenient basis for this representation,
not inserted physical particle-spin observables. The half-angle generators are an
explicit mathematical input. This is not a claim that spin emerged from delta_tau.

## Prediction

The two lifted matrices S and −S induce the same Lorentz transformation. Starting
from +I, a continuous 2π rotation reaches −I while every vector returns; a 4π
rotation returns the lift to +I. Global sign leaves bilinear observables unchanged,
but a relative sign against a coherent reference changes recombination.
Experiment 06's exact Lorentz holonomies must be covered by the lifted products.

## Standard result to compare against

With metric `eta=diag(1,-1,-1,-1)`, c=1 and coordinates `(t,x,y,z)`, use

```text
sigma_0 = I₂
sigma_x = [[0,1],[1,0]]
sigma_y = [[0,-i],[i,0]]
sigma_z = [[1,0],[0,-1]]
X = t I₂ + x sigma_x + y sigma_y + z sigma_z
x_mu = trace(sigma_mu X)/2
 det(X) = t²-x²-y²-z²
X' = S X S†
Lambda(S) = Lambda(-S)
```

Construct Lambda by transforming each Hermitian basis matrix and extracting its
four-vector as a column. The inverse formula uses the four basis matrices as
written, with no additional spatial minus signs.

The algebraic identity `(-S)X(-S)†=SXS†` holds for every X; vector samples check
its numerical realization. The standard kernel is `{+I,-I}`. A single endpoint
Lambda does not determine which lift a continuous path from a chosen start reaches.
For background see [David Tong's Lorentz and spinor representation notes](https://www.damtp.cam.ac.uk/user/tong/qft/qfthtml/S4.html).

## What result would falsify this version of the idea

Fail the implementation if the covering map breaks the metric, determinant,
sign kernel, group composition, known boost convention, 2π/4π returns, bilinear
sign invariance, coherent analytic prediction, or exact Experiment 06 lift.
Every residual has a predeclared absolute tolerance of `1e-10`; nonzero history
signals must exceed `1e-6`. Negative tests corrupt critical checks to verify
that they cannot be reported as PASS. A numerical failure is an implementation
or conditioning issue to investigate, not a falsification of established group theory.

Manual sign flips, wrapped/artificial periodic variables, or calling the imported
half-angle behavior an emergence result would invalidate the interpretation.

## Why this experiment matters

Experiment 06 established noncommutativity and holonomy with a 2π vector return.
Those properties alone did not produce spinors. Experiment 07 measures precisely
the extra sign/path information supplied by the standard double cover while
preserving the same Lorentz transformations.

## Method

1. Implement reusable conversion, boost, rotation, covering and bilinear utilities
   in `src/projection_lab/spin.py`. Use SciPy matrix exponentials, complex128 and float64.
2. Check 130 transformations: identity, 18 axis boosts, 15 rotations, and 96
   deterministic random exponentials of traceless complex matrices (seed 707).
   Verify 135 four-vectors, determinant identity, direct action, group composition,
   proper orthochronous component and sign invariance. Unit tests additionally
   compare arbitrary axes with closed-form boosts and Rodrigues rotations.
3. Numerically compare **both** boost signs with the existing Experiment 06
   `exp(a K_i)` for x, y and z. The matching convention is
   `S(n,a)=exp(+a n.sigma/2)`.
4. Use `S(n,theta)=exp(-i theta n.sigma/2)` for right-handed spatial rotations.
   This covers `exp(-theta J(n))`: Experiment 06's `Jz=[Kx,Ky]` rotates +x toward
   −y. Its lifted commutator is `+i sigma_z/2`; a unit test checks this sign.
5. Sweep 801 unwrapped angles from 0 to 4π and separately evaluate all five
   multiples of π. No sign is selected again along the path.
6. Apply the rotations to `(1,0)` and the normalized generic state
   `(sqrt(0.3),sqrt(0.7)*exp(0.6i))`. Use the latter for the moving vector plot.
   Compute `n_i=psi† sigma_i psi/(psi†psi)`. The axis eigenstate's n is constant.
7. For the axis eigenstate, recombine with an unchanged reference:
   `I_plus=||psi_ref+psi_rot||²/4=cos²(theta/4)` and
   `I_minus=sin²(theta/4)`. This is a **mathematical coherent-branch diagnostic**,
   not a new physical experiment proposal.
8. Compare 46 exact boost loops, with parameters from 0.001 to 1, plus zero and
   negative controls. Reuse `lorentz.loop` and the four `history_measurements`
   from Experiment 06, at a=b=0.3. Multiply words as printed, rightmost factor
   first on columns; equivalently frame updates use F ← F U. Subdivide each
   loop factor into eight steps and check the covering at every prefix.
9. Save pairwise Frobenius distances for both representations, and distances
   modulo sign. S1/S2 differ at both levels; S3/S4 cancel at both levels. Small
   loops are not expected to produce opposite-sign endpoints automatically.
10. Compare no rotation, continuous 2π, and continuous 4π using 32, 128 and 512
    incremental products. Check every prefix and the closed-form endpoint.
    This tests roundoff stability, not a numerical proof of homotopy theory.

Matrix distances use Frobenius norms; state/vector distances use Euclidean norms
in a fixed laboratory basis. These are not Lorentz-invariant distances.
`||I-(-I)||=2 sqrt(2)` is nonzero; there is no maximum distance over unbounded
SL(2,C). Rotations are unitary; boosts need not preserve the Euclidean spinor norm.

## Measurements

Each run saves strict `summary.json`, 15 CSV tables, `report.md`, and six figures
in PNG and SVG. Complex matrices are serialized as real and imaginary arrays.
The record includes seed, tolerances, matrices, maximum residuals, source hashes,
Git revision/dirty state, command, runtime and dependency versions. Existing
output directories must be empty; prior evidence is never overwritten.

Run from the repository root with the installed project environment:

```sh
python experiments/07_spinor_emergence/experiment.py
```

On Windows use `.venv\Scripts\python.exe`. The default destination is
`results/07_spinor_emergence/runs/<UTC run ID>/`; `--output-dir PATH` selects an
empty destination. Exit codes are 0 for PASS, 1 for failed checks, 2 for invalid CLI input.

## Results

The [recorded run](../../results/07_spinor_emergence/runs/20260909T170659_695247Z/report.md)
passes **34/34 checks**, reproducing the standard spin-group double cover.

| Measurement | Maximum absolute residual |
| --- | ---: |
| det(S)−1, including incremental endpoints | 4.441e-14 |
| Minkowski metric preservation | 1.776e-13 |
| Lambda(S)−Lambda(−S) | 0 |
| Matched Experiment 06 boosts | 7.851e-16 |
| Covering-map composition | 2.473e-15 |
| Exact Experiment 06 holonomy / histories | 3.014e-15 |
| Bilinear sign difference | 0 |
| Coherent interference analytic error | 2.220e-16 |

| θ | Vector distance from I | Lift distance from +I | Lift distance from −I |
| --- | ---: | ---: | ---: |
| 0 | 0 | 0 | 2.828427 |
| π | 2.828427 | 2 | 2 |
| 2π | approximately 0 | 2.828427 | approximately 0 |
| 3π | 2.828427 | 2 | 2 |
| 4π | approximately 0 | approximately 0 | 2.828427 |

The report retains unrounded controls and all residual maxima. I_plus at
0, 2π, 4π is 1, approximately 0, 1; I_minus is 0, 1, approximately 0.
No unexpected mathematical behavior was found. Exact zero sign residuals follow
from sign cancellation; larger incremental errors reflect roundoff accumulation.

Figures in the recorded run's
[figures directory](../../results/07_spinor_emergence/runs/20260909T170659_695247Z/figures/):

- `01_vector_and_lift`: same vector orientation, different lifted state.
- `02_covering_sign`: S and −S produce the same Lorentz transformation.
- `03_spinor_and_observable`: vector return versus spinor return.
- `04_relative_interference`: relative sign and coherent recombination.
- `05_holonomy_lift`: exact Experiment 06 holonomy-lift mismatch.
- `06_path_endpoints`: identical Lorentz endpoints, different lifted path endpoints.

Optional repeated-holonomy accumulation is **not implemented**. Finite boost
components are retained in the exact comparison. Approaching a pure 2π rotation
by repeated finite loops needs separate contamination control; no such claim
is needed for these direct rotation and covering tests.

## Interpretation

**ESTABLISHED SPIN-GROUP MATHEMATICS:** The Lorentz/vector representation identifies
S and −S as one spacetime transformation. A continuously lifted 2π path from +I
ends at −I; 4π returns it to +I. The 2π SO(3) loop represents the nontrivial class
of `pi_1(SO(3))=Z2`. Vector and bilinear observables forget global sign. A relative
sign between coherent branches can change recombination. This is the expected
behavior of the representation deliberately introduced here.

**PROJECT-SPECIFIC INTERPRETATION:** If delta_tau is assumed to drive Lorentz
transformations through `a_i=kappa*delta_tau_i`, its continuous Lorentz path admits
the same standard spin-group lift as any other continuous Lorentz path, once an
initial lift is chosen. This does not establish that delta_tau physically generates
spinors or that the lifted sign is a physical degree of freedom.

The unresolved question is: **What additional physical principle makes S, with
physically meaningful coherent relative phases, the underlying state rather than
only Lambda(S)?** This experiment supplies no such principle. It derives neither
intrinsic particle spin nor an electron model from the earlier assumptions.

## Status

**PASS — standard spin-group double cover reproduced.** Implemented and run.
Validation: 248 repository tests passed, including 47 Experiment 07 tests. After
the final report table-formatting change, all 12 runner/artifact tests passed
again. Pytest used a workspace-local `--basetemp` because the environment's
default temporary directory was inaccessible. Saved source hashes were verified.
The folder retains its historical `07_spinor_emergence` name for continuity;
the experiment's title and conclusion make no emergence claim. Stop after 07.

## Notes

The two-component representation is a Weyl-spinor transformation space. A Dirac
spinor combines two Weyl spinors of opposite chirality. This is a documentation-only
roadmap connection. No Dirac equation, QED, particle interactions, or later
experiment is implemented.
