# Experiment 06 — Clifford holonomy

**PASS** — known Lorentz/Clifford structure reproduced.

## ESTABLISHED LORENTZ/CLIFFORD MATHEMATICS

Real 4×4 vector/tetrad representation, coordinates (t,x,y,z), eta=diag(1,-1,-1,-1), c=1. Parameters are dimensionless.
Active column vectors: in Ux Uy, Uy acts first. Sequence labels denote printed group words, equivalently chronological frame updates F ← F U.
A loop means a group commutator word with zero signed parameter totals; no closed spacetime trajectory is asserted.
All matrix distances are Frobenius norms in the fixed laboratory basis, not Lorentz-invariant observables.

### Exact generators

Kx
```text
 0  1  0  0
 1  0  0  0
 0  0  0  0
 0  0  0  0
```

Ky
```text
 0  0  1  0
 0  0  0  0
 1  0  0  0
 0  0  0  0
```

Kz
```text
 0  0  0  1
 0  0  0  0
 0  0  0  0
 1  0  0  0
```

Jx
```text
 0  0  0  0
 0  0  0  0
 0  0  0  1
 0  0 -1  0
```

Jy
```text
 0  0  0  0
 0  0  0 -1
 0  0  0  0
 0  1  0  0
```

Jz
```text
 0  0  0  0
 0  0  1  0
 0 -1  0  0
 0  0  0  0
```

Jx=[Ky,Kz], Jy=[Kz,Kx], Jz=[Kx,Ky]. With epsilon_xyz=+1:
`[Ki,Kj]=epsilon_ijk Jk`, `[Ji,Jj]=-epsilon_ijk Jk`, `[Ji,Kj]=-epsilon_ijk Kk`.
Thus positive Jz takes +x toward -y. The cross-product vector labels J(v), not the opposite right-handed rotation convention.

### Analytic calibration and expansion

Independent boost benchmark: B00=cosh(a), B0i=Bi0=sinh(a)n_i, Bij=delta_ij+(cosh(a)-1)n_i n_j.
For rotation generators, exp(theta J)=I+sin(theta)J+(1-cos(theta))J². Finite inverses, determinant +1 and time orientation are checked.
BCH gives log(H)=ab Jz + (a²b/2)Ky - (ab²/2)Kx + O((|a|+|b|)^4).
For a=b=epsilon: log(H)=epsilon² Jz + epsilon³(Ky-Kx)/2 + epsilon⁴ Jz/3 + O(epsilon⁵).
Consequently ||H-I||_F ~ sqrt(2) epsilon², normalized linear-generator error ~ epsilon, boost coefficient norm ~ epsilon³/sqrt(2).

Maximum finite metric residual: **4.85472719e-13**.
Maximum algebra/commutator residual: **0**.
Maximum independent elementary-transformation error: 3.84592537e-16.
Maximum independent loop-product error: 2.4952247e-15.

### Scalar and ordering controls

Scalar U(1): 967 pairs; maximum order difference 0; maximum loop residual 4.47545209e-16.
Independent scalar increments commute; exp(ia)exp(ib)exp(-ia)exp(-ib)=1.
Lorentz order sweep: 31×31 log-spaced (a,b) pairs in [0.01,1]. Zero-parameter controls are saved separately.
||UxUy-UyUx||_F ranges from 0.000141429606 to 2.33328258.

### Loop scaling and extracted coefficients

Principal log(H) is least-squares projected onto vec(Kx,Ky,Kz,Jx,Jy,Jz), with Frobenius Gram matrix 2I and rcond=1e-12.
Imaginary log, off-algebra residual, Lie-algebra metric condition, and exponential reconstruction are audited. No finite boost components are discarded.
The independent (H-I)/epsilon² diagnostic is not assumed to lie in the algebra. The six projected coefficients and off-algebra residual of unnormalized H-I are also saved as linear_coefficients and linear_projection_residual.

| epsilon | ||H-I|| | normalized error | Kx | Ky | Kz | Jx | Jy | Jz |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.2 | 0.05789350038 | 0.2048985588 | -0.004040431527 | 0.004040431527 | 0 | 0 | 0 | 0.04053890662 |
| 0.1 | 0.01422470921 | 0.1006113677 | -0.0005012533427 | 0.0005012533427 | 0 | 0 | 0 | 0.01003341969 |
| 0.05 | 0.003540691106 | 0.05007639655 | -6.253908856e-05 | 6.253908856e-05 | 0 | 0 | 0 | 0.00250208468 |
| 0.02 | 0.0005658174232 | 0.02000488897 | -4.000400043e-06 | 4.000400043e-06 | 0 | 0 | 0 | 0.0004000533388 |
| 0.01 | 0.0001414296059 | 0.01000061111 | -5.000125003e-07 | 5.000125003e-07 | 0 | 0 | 0 | 0.0001000033334 |

Log-log slopes using epsilon=[0.05, 0.02, 0.01]: holonomy 2.00089383; boost coefficients 3.00038341; Jz correction 4.00039620.

### Finite loop is not a pure rotation

Use the unique lab-frame decomposition H=B R, where B is the rotation-free boost carrying e0 to H e0 and R fixes e0.
With u=H_spatial,0 and gamma=H00: B00=gamma, B0i=Bi0=u_i, Bij=delta_ij+u_i u_j/(gamma+1); R=B^-1 H.
The reported right-handed z angle of R is distinct from the Jz coefficient of log(H).

| epsilon | ||H-I|| | residual boost rapidity | R right-handed z angle (rad) |
| ---: | ---: | ---: | ---: |
| 0.01 | 0.0001414296059 | 7.07124459e-07 | -0.0001000033334 |
| 0.2 | 0.05789350038 | 0.005713641804 | -0.04053879633 |
| 1 | 2.471416384 | 0.8744625762 | -1.361615159 |

### Arbitrary directions

64 deterministic random pairs (NumPy seed 606), plus parallel, antiparallel and perpendicular controls.
Bilinearity and antisymmetry give [K(n1),K(n2)]=J(n1×n2). Since the J Gram matrix is 2I, ||[K(n1),K(n2)]||_F=sqrt(2)|n1×n2|.
Maximum commutator residual 0; projected coefficient-vector error 2.54384052e-16.
At epsilon=.01, maximum normalized loop-rotation vector error 3.93602609e-05; maximum unit-axis error 1.08931543e-11.
Parallel/antiparallel axes are undefined (JSON null), not assigned a physical axis. The perpendicular coefficient magnitude is 1.

## PROJECT INTERPRETATION / TOY MAPPING

a_i=kappa delta_tau_i, kappa=1.5, d=.2, giving a=.3. This is an imposed mathematical mapping, not evidence that delta_tau generates physical boosts or equals proper time.
S1=X Y X^-1 Y^-1; S2=Y X Y^-1 X^-1; S3=X X^-1 Y Y^-1; S4=X Y Y^-1 X^-1.
Every sequence has the exact same signed-step multiset, four step magnitudes .2, and zero x/y/z delta_tau totals.

| Sequence | ||R-I|| | scalar phase residual |
| --- | ---: | ---: |
| S1 | 0.1340197614 | 2.267878662e-16 |
| S2 | 0.1340197614 | 2.267878662e-16 |
| S3 | 2.240504758e-16 | 2.267878662e-16 |
| S4 | 1.169775292e-16 | 2.267878662e-16 |

| D_ij | S1 | S2 | S3 | S4 |
| --- | ---: | ---: | ---: | ---: |
| S1 | 0 | 0.267762951 | 0.134019761 | 0.134019761 |
| S2 | 0.267762951 | 0 | 0.134019761 | 0.134019761 |
| S3 | 0.134019761 | 0.134019761 | 0 | 1.1631726e-16 |
| S4 | 0.134019761 | 0.134019761 | 1.1631726e-16 | 0 |

## 2pi negative control

| theta | ||exp(theta Jz)-I|| |
| --- | ---: |
| 0 pi | 0 |
| 1 pi | 2.828427125 |
| 2 pi | 7.622052296e-16 |
| 4 pi | 1.524410459e-15 |

**Noncommuting Lorentz orientation and holonomy do NOT by themselves produce spinor 4pi behavior in the vector representation.**

## Checks and numerical limitations

Thresholds were declared before running: absolute numerical residual 1e-10; finite signal >1e-6; fitted slope error <.08; final normalized generator error <.015; Jz leading relative error <.001; unit-axis error <1e-6.
Threshold sensitivity at 1e-12, 1e-10, 1e-8 also changes least-squares rcond and compares independently recomputed hyperbolic-function products. This is not a claim that expm exposes a tunable tolerance or a higher-precision arithmetic study.
The tested principal logs are real and reconstruct H within tolerance. Large arbitrary loops outside the sampled range may require separate logarithm branch analysis.
Finite-loop boost terms are expected; there was no unexplained departure from known Lorentz composition. No Wigner rotation for a different loop, frame, or factorization is substituted as a benchmark.

- algebra: PASS
- metric_preservation: PASS
- finite_benchmark_inverse_and_component: PASS
- scalar_commutes_and_loop_identity: PASS
- orientation_order_signal: PASS
- zero_parameter_control: PASS
- nonidentity_zero_sum_loop: PASS
- small_loop_quadratic: PASS
- normalized_generator_converges: PASS
- Jz_leading_coefficient: PASS
- boost_components_cubic: PASS
- Jz_correction_quartic: PASS
- other_components_zero: PASS
- log_and_finite_decomposition_valid: PASS
- independent_loop_benchmark: PASS
- finite_loop_boost_retained: PASS
- arbitrary_cross_product: PASS
- parallel_control: PASS
- perpendicular_maximum: PASS
- finite_direction_axes: PASS
- histories_same_totals_and_multiset: PASS
- histories_distinguished: PASS
- cancelling_histories_identity: PASS
- history_scalar_identity: PASS
- vector_2pi_and_4pi_return: PASS
- vector_pi_nonidentity: PASS
- tolerance_and_reference_stability: PASS

## Plain answers

A. Yes. Orientation retains order information absent from the commuting scalar-phase control.
B. Yes. Signed directional totals can vanish while the ordered transformation is nonidentity.
C. Jz=[Kx,Ky], with log(H)=ab Jz to leading order in this convention.
D. Yes. Arbitrary-direction commutators follow J(n1×n2); parallel directions commute.
E. The retained effect is known Lorentz/Wigner-type geometry. Nothing beyond that appeared; the finite word includes a residual boost.
F. No. This vector representation already returns at 2pi, and also at 4pi.
G. A future test needs the double cover Spin^+(1,3) ≅ SL(2,C) → SO^+(1,3), with kernel {+1,-1}, or its spatial restriction Spin(3) ≅ SU(2) → SO(3); a continuous path lift from a chosen initial sheet; and a spin representation on which the central -1 acts nontrivially. If assessing state return, retain the lifted sign and specify vector versus projective-ray equality. This extra structure must be explicitly introduced and audited, not forced through a half-angle rule. None is implemented here.
See [John Baez, spinors and the Lorentz double cover](https://math.ucr.edu/home/baez/week196.html) for the double-cover background. A sign on an isolated quantum state is not itself a distinct ray; an operational phase comparison would require a reference.
The experiment does not derive time-caused rotation, physical boosts from delta_tau, particle spin, or a Clifford algebra from scalar phase. Experiment 07 remains unimplemented.

## Evidence

[Full measurements, conventions, tolerances and provenance](summary.json)

- [algebra.csv](algebra.csv)
- [finite_calibration.csv](finite_calibration.csv)
- [scalar.csv](scalar.csv)
- [order_sweep.csv](order_sweep.csv)
- [small_loops.csv](small_loops.csv)
- [loop_sweep.csv](loop_sweep.csv)
- [directions.csv](directions.csv)
- [histories.csv](histories.csv)
- [rotation_controls.csv](rotation_controls.csv)
- [rotation_sweep.csv](rotation_sweep.csv)
- [zero_controls.csv](zero_controls.csv)
- [tolerance_sensitivity.csv](tolerance_sensitivity.csv)
- [history_distances.csv](history_distances.csv)
- [figures/01_order_sensitivity.png](figures/01_order_sensitivity.png)
- [figures/01_order_sensitivity.svg](figures/01_order_sensitivity.svg)
- [figures/02_zero_sum_holonomy.png](figures/02_zero_sum_holonomy.png)
- [figures/02_zero_sum_holonomy.svg](figures/02_zero_sum_holonomy.svg)
- [figures/03_generator_convergence.png](figures/03_generator_convergence.png)
- [figures/03_generator_convergence.svg](figures/03_generator_convergence.svg)
- [figures/04_direction_cross_product.png](figures/04_direction_cross_product.png)
- [figures/04_direction_cross_product.svg](figures/04_direction_cross_product.svg)
- [figures/05_history_distances.png](figures/05_history_distances.png)
- [figures/05_history_distances.svg](figures/05_history_distances.svg)
- [figures/06_vector_rotation_return.png](figures/06_vector_rotation_return.png)
- [figures/06_vector_rotation_return.svg](figures/06_vector_rotation_return.svg)
