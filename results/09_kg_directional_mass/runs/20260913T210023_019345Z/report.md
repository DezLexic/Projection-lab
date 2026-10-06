# Experiment 09 — Klein-Gordon Directional-Mass Equivalence

**PASS**

## Analytic equivalence and scope

**ESTABLISHED PHYSICS:** with metric (+---), c=hbar=1, Box=partial_t²-nabla², the ordinary free scalar equation is (Box+m²)phi=0. Substitution of m²=A²-|B|² gives the identical differential equation whenever the invariants match. The numerical work calibrates this identity; it does not discover or derive KG. [Reference: David Tong, classical scalar fields](https://www.damtp.cam.ac.uk/user/tong/qft/qfthtml/S1.html).

**PROJECT INTERPRETATION:** rho>=0 is an effective sphere of directions, not a literal particle interior. Its compression to mass is compatible with ordinary KG; the full rho has no coupling to this field. B is never used as spatial wave momentum k.

Dimensional form: Box=c^(-2)partial_t²-nabla²; (Box+m²c²/hbar²)phi=0; m_rho=sqrt(A²-|B|²)/c, A=E/c.

## Method and normalization

Target m=1. Six distinct smooth positive shapes are used. Isotropic, dipole (1+0.5 n_x), qz (1+0.8 Q_z), qxy (1+0.4 Q_xy) reuse Experiment 03. Q_z=(3 n_z²-1)/2 and Q_xy=n_x²-n_y². Mixed is 1+0.25 n_x+0.35 Q_z+0.15 Q_xy+0.2 P_3(n_z). The seeded random shape is 1+sum a_j P_lj(n dot u_j), 12 terms, degrees 1..6 twice, sum |a_j|=0.95, seed=90210. All coefficients and axes are saved in summary.json.

Two separate tracks use Fibonacci N=500,2000,10000 and shared equal-area integration. Fixed-continuum densities use analytic A/B normalization, held unchanged across N; these measure quadrature convergence. Matched densities are rescaled once on each grid and reintegrated, so their errors are already roundoff and need not decrease monotonically. No fabricated convergence is inferred from renormalization.

Real initial phi=exp(-x²/18)cos(1.2x), pi=0; periodic x in [-60,60), 512 samples; 161 observations t=0..20. Every run independently evolves phi_hat(t)=phi_hat(0)cos(omega t)+pi_hat(0)sin(omega t)/omega, omega=sqrt(k²+m²), with the zero-frequency limit evaluated by sinc. This is exact time evolution of the Fourier interpolant; observation spacing is not a timestep. Spatial refinement 64/128/256/512 is checked against 2048 points; a doubled domain at equal dx checks wraparound. No reflecting boundaries are used.

Energy is 1/2 integral (|pi|²+|phi_x|²+m²|phi|²) dx, evaluated by Parseval. Field L2 includes dx; Linf is the sampled maximum. Phase-space L2 is sqrt(integral (|delta phi|²+|delta pi|²) dx) in these fixed natural units. Plane residuals use independent centered x/t second differences at h=.08,.04,.02.

## Matched directional states at N=10000

| State | A | Bx | By | Bz | m_rho | rho L2 |
|---|---:|---:|---:|---:|---:|---:|
| isotropic | 1 | 5.95928898e-07 | 7.11873407e-07 | 5.21772296e-18 | 0.9999999999999998 | 0.282094792 |
| dipole | 1.01418520093 | 0.169031422 | 7.17652559e-07 | 5.2177944e-08 | 1 | 0.297778529 |
| qz | 1 | 1.07277067e-06 | 1.28148998e-06 | 2.00848452e-17 | 1 | 0.299605386 |
| qxy | 1 | 5.95613726e-07 | 7.12064137e-07 | -1.07470002e-08 | 1 | 0.288049956 |
| mixed | 1.00349048052 | 0.0836250231 | 9.45017389e-07 | 1.94281951e-08 | 1 | 0.291041969 |
| random | 1.00036679766 | 0.0240537763 | -0.0108477182 | -0.00612149633 | 1 | 0.283797082 |

## Measured results

- Maximum matched mass error, all N/states: 6.66134e-16.
- Maximum dispersion error: 8.88178e-16.
- Plane-wave finest residuals: standard 0.000633213; directional 0.000633213. Maximum difference between residual arrays: 4.59734e-12. The nonzero residual is second-difference truncation.
- Matched field maxima: L2 1.20531e-14; Linf 4.46865e-15; phase-space L2 2.0418e-14.
- Exact-invariant controls: maximum Linf 0. This tests identical inputs, not independent solver correctness; plane-wave, spatial, zero-mode, and energy checks provide calibration.
- Standard initial energy 3.31744609206; standard relative drift 2.22045e-16; maximum directional/raw relative drift 2.22045e-16; maximum matched energy difference 2.66454e-15.
- qz versus qxy: full-state L2 0.116538, relative L2 0.388973, higher-power distance 0.00679061, maximum KG field L2 4.934e-15. Experiment 03 information loss persists.
- Doubled-domain maximum field difference 6.34501e-16; massless nonzero-velocity zero-mode error 0.
- Optional total four-vector boost, rapidity 0.7: maximum invariant error 7.77156e-16. No full-rho boost is attempted.

### Fixed-continuum sphere refinement (no sampled renormalization)

| State | mass error N=500 | N=2000 | N=10000 | field L2 N=500 | N=2000 | N=10000 |
|---|---:|---:|---:|---:|---:|---:|
| isotropic | 5.66091e-10 | 1.61676e-11 | 4.30767e-13 | 8.48091e-09 | 2.42215e-10 | 6.45161e-12 |
| dipole | 3.21572e-06 | 2.7897e-07 | 2.04045e-07 | 4.81764e-05 | 4.1794e-06 | 3.0569e-06 |
| qz | 1.60182e-06 | 1.00052e-07 | 4.0014e-09 | 2.39977e-05 | 1.49894e-06 | 5.99471e-08 |
| qxy | 4.13919e-06 | 2.79656e-07 | 1.21721e-09 | 6.20113e-05 | 4.18968e-06 | 1.82357e-08 |
| mixed | 4.86115e-06 | 4.13224e-07 | 7.9416e-08 | 7.28275e-05 | 6.19073e-06 | 1.18977e-06 |
| random | 1.22789e-05 | 1.21344e-06 | 1.86282e-07 | 0.000183957 | 1.81793e-05 | 2.7908e-06 |

Fibonacci quadrature does not guarantee pointwise monotonic errors. The declared gate requires each family to improve by at least a factor 1/0.15 from coarse to fine, or reach its roundoff floor, and also satisfy absolute finest-grid limits.

### Independent KG spatial refinement

| Grid | field L2 vs 2048 | Linf |
|---|---:|---:|
| 64 | 0.325304 | 0.0826432 |
| 128 | 2.74147e-10 | 4.64016e-11 |
| 256 | 5.42986e-16 | 2.26309e-16 |
| 512 | 5.66583e-16 | 2.31275e-16 |

41/81/161 observation schedules agree at common times to 0.

### Deliberate mass mismatch

| delta m / m | field L2 | dispersion error | Linf vs ordinary same changed mass |
|---|---:|---:|---:|
| 0 | 4.88381e-15 | 4.44089e-16 | 1.54046e-15 |
| 0.001 | 0.0149856 | 0.001 | 6.48787e-16 |
| 0.005 | 0.0749976 | 0.005 | 7.84109e-16 |
| 0.01 | 0.150118 | 0.01 | 2.05392e-15 |
| 0.02 | 0.30038 | 0.02 | 2.65071e-15 |
| 0.05 | 0.744934 | 0.05 | 1.06165e-15 |

### Massless limit

Two equal point beams at +/- half-angle theta have A=1, |B|=cos(theta), m²=sin²(theta). They approach one aligned beam with exact null invariant. These are positive point measures, not smooth densities on the finite sphere grid. The finite-angle error is a known nonzero mass, separate from integration error.

| Half-angle | m² | dispersion error | field L2 vs massless |
|---|---:|---:|---:|
| 0.3 | 0.0873322 | 0.29552 | 0.853813 |
| 0.1 | 0.00996671 | 0.0998334 | 0.102327 |
| 0.03 | 0.00089973 | 0.0299955 | 0.00926633 |
| 0.01 | 9.99967e-05 | 0.00999983 | 0.00103013 |
| 0.003 | 8.99997e-06 | 0.003 | 9.27173e-05 |
| 0 | 0 | 0 | 0 |

## Acceptance checks

| Check | Result |
|---|---|
| positive_densities | PASS |
| matched_mass | PASS |
| matched_dispersion | PASS |
| matched_fields | PASS |
| matched_energy | PASS |
| energy_conservation | PASS |
| exact_invariant | PASS |
| distinct_states | PASS |
| distinct_higher_modes | PASS |
| finest_sphere_mass | PASS |
| finest_sphere_field | PASS |
| sphere_refinement | PASS |
| plane_residual | PASS |
| plane_equivalence | PASS |
| plane_refinement | PASS |
| plane_detects_wrong_mass | PASS |
| spatial_refinement | PASS |
| time_observation_invariance | PASS |
| domain_check | PASS |
| mismatch_sensitive | PASS |
| mismatch_matches_ordinary | PASS |
| massless_limit | PASS |
| massless_invariant | PASS |
| massless_zero_mode | PASS |
| boost_invariant | PASS |

Thresholds are declared before execution in experiment.py and recorded in summary.json. Failed gates require debugging quadrature, normalization, signs/units, solver, boundary effects, and accidental double-counting of B before interpretation.

## Answers and interpretation

A. **Yes.** In natural units m=sqrt(A²-|B|²) leaves the equation unchanged when the invariant equals m².
B. **Yes.** Different rho states with equal invariant give identical free KG dynamics for identical initial data; computed matches agree to roundoff.
C. **No.** Standard KG sees no higher angular information when only the scalar invariant is supplied.
D. **No unexplained differences.** Matched states differ only at roundoff; fixed-normalization quadrature errors and underresolved spatial errors decrease with refinement.
E. **Yes.** Changing the directional invariant changes KG exactly as the same change of ordinary mass.
F. **Yes.** The aligned beam is exactly massless; the two-beam sequence converges to its dispersion and evolution.
G. **A compatible representation of mass.** Nothing here requires rho to be an additional physical degree of freedom.

## Limitations and next question

Only a constant scalar invariant enters a free 1+1D periodic scalar field. No full-rho coupling, angular dynamics, phase coupling, quadrupole stress, or full-distribution boost is implemented. No KG derivation, literal null constituents, hidden-mode physical reality, mass spectrum, Yang-Mills mass gap, gravity, or spin derivation follows. Can rho be physically literal? The stress-energy / Pi_ij question remains open. Implementation stops after Experiment 09; no Dirac experiment.

## Evidence

[Summary and provenance](summary.json), [state measurements](states.csv), [angular power](powers.csv), [harmonics](coefficients.csv), [all pairs](pairs.csv), [field/energy traces](evolution.csv), [dispersion](dispersion.csv), [plane residuals](plane_waves.csv), [spatial refinement](spatial.csv), [observation schedules](time_sampling.csv), [mismatch](mismatch.csv), [massless controls](massless.csv), [boost](boost.csv), [sampled arrays](arrays.npz).

![01_directional_states.png](figures/01_directional_states.png)
![02_dispersion.png](figures/02_dispersion.png)
![03_wave_packet.png](figures/03_wave_packet.png)
![04_convergence.png](figures/04_convergence.png)
![05_hidden_structure.png](figures/05_hidden_structure.png)
![06_mass_mismatch.png](figures/06_mass_mismatch.png)
![07_massless_limit.png](figures/07_massless_limit.png)
