# Experiment 07 — Spinor Lift and the Double Cover

**PASS — standard spin-group double cover reproduced. 34/34 checks; absolute tolerance 1.0e-10.

Run `20260909T170659_695247Z`; deterministic seed 707. See [strict JSON](summary.json).

## Conventions and independent validation

`sigma_0=I`, `sigma_x=[[0,1],[1,0]]`, `sigma_y=[[0,-i],[i,0]]`, `sigma_z=diag(1,-1)`. 
`X=t I+x sigma_x+y sigma_y+z sigma_z`; `det(X)=t²−x²−y²−z²`; metric (+---), c=1.
The covering map transforms each Hermitian basis matrix by `S X S†` and extracts its four coordinates as a column.

`S(n,a)=exp(+a n.sigma/2)` covers Experiment 06 `exp(a K(n))`; all three axes and both signs are checked. 
`S(n,theta)=exp(−i theta n.sigma/2)` covers `exp(−theta J(n))`, a right-handed rotation. Experiment 06 J has the opposite rotation sign.
Products multiply as printed; the rightmost factor acts first on a column. Incremental frame updates use F ← F U on both levels.

The half angle is the normalization of the deliberately introduced spin representation. No sign is manually flipped and no angle is wrapped.
Distances use Frobenius matrix norms and Euclidean state/vector norms in a fixed basis. They are not Lorentz-invariant distances. 
`||I−(−I)||=2√2`; there is no maximum distance over the unbounded group SL(2,C).

Calibration uses 130 transformations (identity, rotations, boosts, 96 deterministic random exponentials of traceless complex matrices) and 135 four-vectors, including basis, null, timelike and spacelike controls.
Checks include the Minkowski determinant identity, vector conversion, direct vector action, group composition, proper orthochronous component, 
independent 4x4 exponentials, and the sign kernel. The algebraic identity `(-S)X(-S)†=SXS†` establishes equality for every vector; sampling is a numerical check.

## Maximum numerical residuals

| Check | Maximum absolute residual |
| --- | ---: |
| determinant | 4.440892e-14 |
| metric | 1.776357e-13 |
| lorentz_determinant | 1.776357e-13 |
| cover_sign | 0.000000e+00 |
| vector_roundtrip | 4.440892e-16 |
| minkowski_determinant | 3.603878e-15 |
| vector_action | 1.017536e-15 |
| homomorphism | 2.473363e-15 |
| boost_match | 7.850501e-16 |
| rotation_reference | 2.465673e-13 |
| bilinear_sign | 0.000000e+00 |
| spinor_norm | 4.440892e-16 |
| interference_analytic | 2.220446e-16 |
| interference_complement | 4.440892e-16 |
| holonomy_match | 3.013566e-15 |
| holonomy_prefix_match | 1.549202e-14 |
| spinor_2pi | 1.707372e-16 |
| spinor_4pi | 2.449294e-16 |
| bilinear_return | 4.965068e-16 |
| path_refinement | 1.037347e-13 |
| holonomy_subdivision | 4.395908e-15 |

Metric/determinant maxima include incremental path endpoints; extra products accumulate floating-point roundoff.

## Rotation controls

All distances below are Frobenius norms.

| θ | Vector distance from I | Lift distance from +I | Lift distance from −I |
| --- | ---: | ---: | ---: |
| 0π | 0.000000e+00 | 0.000000e+00 | 2.828427e+00 |
| 1π | 2.828427e+00 | 2.000000e+00 | 2.000000e+00 |
| 2π | 3.463824e-16 | 2.828427e+00 | 1.731912e-16 |
| 3π | 2.828427e+00 | 2.000000e+00 | 2.000000e+00 |
| 4π | 6.927648e-16 | 3.463824e-16 | 2.828427e+00 |

## State, observable, and relative phase

Both ψ₀=(1,0) and ψ₀=(√0.3,√0.7 exp(0.6i)) reach −ψ₀ at 2π and +ψ₀ at 4π. 
The normalized bilinear vector `n_i=ψ†σ_iψ/(ψ†ψ)` returns at 2π and is unchanged by global sign. 
The axis eigenstate has constant n throughout; the generic state in Figure 3 shows an actual rotating orientation.

For the axis eigenstate the fixed-reference coherent diagnostic is `I_+=||ψ₀+S_z(θ)ψ₀||²/4=cos²(θ/4)` 
and `I_−=sin²(θ/4)`. This is a mathematical coherent-branch diagnostic, not a new physical experiment proposal.

| θ | Numerical I+ | Numerical I− |
| --- | ---: | ---: |
| 0π | 1.000000e+00 | 0.000000e+00 |
| 1π | 5.000000e-01 | 5.000000e-01 |
| 2π | 2.586058e-32 | 1.000000e+00 |
| 3π | 5.000000e-01 | 5.000000e-01 |
| 4π | 1.000000e+00 | 1.499760e-32 |

## Exact Experiment 06 connection

46 (a,b) loops span 0.001 to 1 with zero and negative controls. Each four-factor product is compared with the existing `lorentz.loop` utility. 
Each factor is also subdivided into eight steps and every prefix is compared. No finite-loop boost component is discarded.
S1=XYX⁻¹Y⁻¹, S2=YXY⁻¹X⁻¹, S3=XX⁻¹YY⁻¹, S4=XYY⁻¹X⁻¹ reuse Experiment 06 history_measurements at a=b=0.3.
S1 and S2 remain distinct; S3 and S4 cancel at both levels. Equal Lorentz endpoints agree up to sign; arbitrary small loops need not generate a sign pair.

Pairwise distances: [vector matrix](vector_distances.csv), [lifted matrix](spin_distances.csv), [sign-quotient comparisons](history_pairs.csv).

## Closed path control

The no-rotation, 2π, and 4π paths all end at vector identity; their lifts end at +I, −I, and +I respectively. 
Incremental products at 32, 128, and 512 steps agree with continuous closed-form exponentials. Refinement measures roundoff stability, not a discretization convergence order.
Established interpretation: the 2π loop represents the nontrivial class of π₁(SO(3))=Z₂; the 4π path lifts closed. These numerical endpoints do not prove homotopy theory.

## Optional repeated holonomy

Deferred: finite boost-loop contamination is retained; exact covering and pure-rotation paths suffice. No accumulated-loop 2pi claim is made.

## ESTABLISHED SPIN-GROUP MATHEMATICS

Spin⁺(1,3) ≅ SL(2,C) covers SO⁺(1,3); its rotation subgroup gives SU(2) → SO(3). The lift retains a Z₂/sign distinction invisible to vectors. 
This is standard representation theory deliberately introduced into the experiment. 
For background see [David Tong, Lorentz and spinor representations](https://www.damtp.cam.ac.uk/user/tong/qft/qfthtml/S4.html).

## PROJECT-SPECIFIC INTERPRETATION

If delta_tau is assumed to drive Lorentz transformations through `a_i=kappa*delta_tau_i`, the resulting continuous Lorentz path admits the same 
standard spin-group lift as any other continuous Lorentz path once the initial lift is chosen. This does not establish that delta_tau physically 
generates spinors or that the lifted sign is a physical degree of freedom. Why should the physical state live in S rather than only Lambda(S)? That principle remains absent.

Documentation-only roadmap: this fundamental two-component representation is a Weyl-spinor transformation space. A Dirac spinor combines two Weyl spinors of opposite chirality. 
No Dirac equation, QED, interactions, or later experiment is implemented.

## Plain answers

A. Yes. +S and −S induce exactly the same Lorentz/vector transformation; the sign cancels in S X S†.

B. Yes. After a continuous 2π spatial rotation, the full Lorentz/vector transformation has returned to identity.

C. No. Starting at +I, the continuously lifted 2π path ends at −I.

D. After 4π, both the Lorentz transformation and the lifted state return to their initial matrices.

E. No. Ordinary vector and bilinear observables cannot distinguish a state from its global negative.

F. Yes. Against an unchanged coherent reference, the relative sign changes the recombination diagnostic from constructive to destructive.

G. Yes. The exact Experiment 06 boost holonomies and ordered histories map back consistently, including their finite boost components.

H. The 4π behavior appears because we deliberately introduced the standard spin-group lift and its half-angle generators. It did not emerge from the previous scalar/delta_tau model.

I. A further physical principle must explain why the underlying state lives in the lift S, with physically meaningful coherent relative phases, rather than only in Lambda(S). No such principle or connection to intrinsic particle spin is derived here.


## Unexpected behavior and limitations

No unexpected mathematical behavior in this passing run. 
Exactly zero sign-map residuals are expected from cancellation, not a plotting floor. 
Incremental multiplication produces larger roundoff than direct exponentials. Finite boosts are not unitary and need not preserve a spinor’s Euclidean norm; the norm control here uses rotations only.

## Checks

- PASS: determinant
- PASS: metric
- PASS: lorentz_determinant
- PASS: cover_sign
- PASS: vector_roundtrip
- PASS: minkowski_determinant
- PASS: vector_action
- PASS: homomorphism
- PASS: boost_match
- PASS: rotation_reference
- PASS: bilinear_sign
- PASS: spinor_norm
- PASS: interference_analytic
- PASS: interference_complement
- PASS: holonomy_match
- PASS: holonomy_prefix_match
- PASS: spinor_2pi
- PASS: spinor_4pi
- PASS: bilinear_return
- PASS: path_refinement
- PASS: holonomy_subdivision
- PASS: proper_orthochronous
- PASS: wrong_boost_sign_rejected
- PASS: spin_0_2pi_4pi
- PASS: vector_0_2pi_4pi
- PASS: spin_not_returned_2pi
- PASS: pi_3pi_nonidentity
- PASS: central_sign_separation
- PASS: central_vector_invisibility
- PASS: interference_controls
- PASS: history_cover_fibers
- PASS: histories_order_sensitive
- PASS: histories_cancel
- PASS: path_endpoints

## Figures

- [figures/01_vector_and_lift.png](figures/01_vector_and_lift.png)
- [figures/01_vector_and_lift.svg](figures/01_vector_and_lift.svg)
- [figures/02_covering_sign.png](figures/02_covering_sign.png)
- [figures/02_covering_sign.svg](figures/02_covering_sign.svg)
- [figures/03_spinor_and_observable.png](figures/03_spinor_and_observable.png)
- [figures/03_spinor_and_observable.svg](figures/03_spinor_and_observable.svg)
- [figures/04_relative_interference.png](figures/04_relative_interference.png)
- [figures/04_relative_interference.svg](figures/04_relative_interference.svg)
- [figures/05_holonomy_lift.png](figures/05_holonomy_lift.png)
- [figures/05_holonomy_lift.svg](figures/05_holonomy_lift.svg)
- [figures/06_path_endpoints.png](figures/06_path_endpoints.png)
- [figures/06_path_endpoints.svg](figures/06_path_endpoints.svg)

## Files and provenance

Implementation: `src/projection_lab/spin.py`; Experiment 07 `experiment.py`, `plotting.py`, `reporting.py`, `README.md`. 
Validation: `tests/test_spin.py`, `tests/test_experiment07_runner.py`. Navigation: root README, results README, notes/research_map.md. 
Run outputs: strict summary JSON, 15 CSV tables, this report, six PNG/SVG figure pairs. Earlier run artifacts are preserved.
The JSON records source hashes, revision, pre-existing dirty workspace state, invocation, runtime and dependencies. Stop after Experiment 07.
