# Experiment 05 — phase winding

**PASS**, N=10,000. Parts 1–7; no time evolution.

## Definitions

`psi=sqrt(rho) exp(i chi)`, so the existing directional density is `rho=|psi|²`. c=1, E=A, p=B.
All states have continuum norm squared 1; no grid-dependent normalization, clipping, or momentum correction.
`constant=1/sqrt(4pi)`, `global=constant*exp(i*pi/3)`;
`smooth_±=constant*exp(±2i*z)`, `mixed_±=constant*exp(±i*(2z+0.7xy))`;
`vortex_right=sqrt(3/(8pi))*(x+i*y)`, `vortex_left=conj(vortex_right)`.
The two vortex states share rho=3(1-z²)/(8pi); all six non-vortex states share rho=1/(4pi). Amplitudes are matched within families.

## Four-momentum and phase diagnostics

| State | E | px | py | pz | M | integral grad² (sampled) | integral j² | H_z |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| constant | 1 | 5.959288977e-07 | 7.118734072e-07 | -1.866182989e-17 | 1 | 0 | 0 | 0 |
| global | 1 | 5.959288977e-07 | 7.118734072e-07 | -1.866182989e-17 | 1 | 0 | 0 | 0 |
| smooth_plus | 1 | 5.959288977e-07 | 7.118734072e-07 | -1.814683386e-17 | 1 | 33.50574908 | 0.2121776347 | 9.339882715e-10 |
| smooth_minus | 1 | 5.959288977e-07 | 7.118734072e-07 | -1.814683386e-17 | 1 | 33.50574908 | 0.2121776347 | -9.339882715e-10 |
| mixed_plus | 1 | 5.959288977e-07 | 7.118734072e-07 | -2.931411624e-17 | 1 | 35.96828012 | 0.2277717947 | 3.342072803e-09 |
| mixed_minus | 1 | 5.959288977e-07 | 7.118734072e-07 | -2.931411624e-17 | 1 | 35.96828012 | 0.2277717947 | -3.342072803e-09 |
| vortex_right | 1.000000005 | -1.233099388e-10 | -1.473022328e-10 | 1.851042275e-17 | 1.000000005 | 70.20503243 | 0.1193622291 | 0.9999833384 |
| vortex_left | 1.000000005 | -1.233099388e-10 | -1.473022328e-10 | 1.851042275e-17 | 1.000000005 | 70.20503243 | 0.1193622291 | -0.9999833384 |

H=integral n cross j; its z component measures orientation relative to the declared axis, not intrinsic parity chirality.
The vortex unweighted gradient norm diverges logarithmically in the continuum; its sampled value is resolution-dependent, not a converged finite norm.

## Independent analytic checks

For chi=kz: grad chi=k(e_z-z*n), integral grad²=8pi*k²/3, integral j²=k²/(6pi), integral j=(0,0,2k/3).
For chi=kz+bxy: integral grad²=8pi*k²/3+8pi*b²/5; the cross term integrates to zero.
For the right vortex: grad chi=(-y,x,0)/(x²+y²), j=3(-y,x,0)/(8pi), integral j²=3/(8pi), H=(0,0,1).
Integral rho*grad²=3/2 for a vortex. rho=(1-P2(z))/(4pi), so its only continuum density powers are P0=1/(4pi), P2=1/(20pi).
A smooth nonzero scalar field on S² has a global phase lift, hence integral dchi=0 on every closed loop.
See [Hatcher, covering-space lifting criterion, Proposition 1.33](https://pi.math.cornell.edu/~hatcher/AT/ATch1.pdf) and [MIT Stokes theorem](https://math.mit.edu/~djk/18_022/chapter10/section02.html).

## Closed loops at finest resolution

| State | Loop | Gradient circulation | Wrapped W | Sphere-interpolated W | Expected W |
| --- | --- | ---: | ---: | ---: | ---: |
| mixed_plus | north_small | -2.73218947e-16 | -4.500264e-17 | 2.91274756e-17 | 0 |
| vortex_right | north_small | 6.28319459 | 1 | 1 | 1 |
| vortex_left | north_small | -6.28319459 | -1 | -1 | -1 |
| mixed_plus | north_wide | 9.08995101e-16 | -5.52179632e-19 | 1.6565389e-18 | 0 |
| vortex_right | north_wide | 6.28316247 | 1 | 1 | 1 |
| vortex_left | north_wide | -6.28316247 | -1 | -1 | -1 |
| mixed_plus | south_small | 2.73218947e-16 | 4.500264e-17 | 2.90584531e-17 | 0 |
| vortex_right | south_small | -6.28319459 | -1 | -1 | -1 |
| vortex_left | south_small | 6.28319459 | 1 | 1 | 1 |
| mixed_plus | south_wide | -9.08995101e-16 | 5.52179632e-19 | 9.38705375e-18 | 0 |
| vortex_right | south_wide | -6.28316247 | -1 | -1 | -1 |
| vortex_left | south_wide | 6.28316247 | 1 | 1 | 1 |
| mixed_plus | both_complement | -2.22044605e-16 | 0 | 7.06789929e-17 | 0 |
| vortex_right | both_complement | -1.66533454e-16 | 4.41743706e-17 | -1.76697482e-17 | 0 |
| vortex_left | both_complement | 1.66533454e-16 | -4.41743706e-17 | 1.76697482e-17 | 0 |
| mixed_plus | great_tilted | -8.99892483e-06 | 3.53394965e-17 | 1.41357986e-16 | 0 |
| vortex_right | great_tilted | 6.28308059 | 1 | 1 | 1 |
| vortex_left | great_tilted | -6.28308059 | -1 | -1 | -1 |
| mixed_plus | arbitrary_cap | 2.79350114e-05 | 0 | 7.06789929e-17 | 0 |
| vortex_right | arbitrary_cap | -3.63029524e-06 | 8.83487412e-18 | 4.41743706e-18 | 0 |
| vortex_left | arbitrary_cap | 3.63029524e-06 | -8.83487412e-18 | -4.41743706e-18 | 0 |

North/south cap boundaries use the outward surface orientation. Opposite local signs are essential.
The both-defect domain is the complement of a small defect-free +x cap; its reversed boundary has W=0. A sphere has no preferred interior for a loop.
The tilted great-circle hemisphere contains one core and has W=±1 for vortices. That does not contradict the total charge zero.
Direct loop samples evaluate the field anew. Eight-neighbor inverse-distance complex interpolation separately measures winding from the N-point sphere.
Loop counts track 4*sqrt(N); independent 32/128/512 refinement is saved separately. Wrapped winding is integer already when resolved, so integer error need not decrease monotonically.

## Fixed-probe interactions

Blind detector: integral [1+0.3x+0.2P2(z)]rho. Fixed probes are smooth_plus and vortex_right, each held unchanged across every state.
C=integral conj(probe)*psi. |C|² is global-phase invariant; the phase of C and integral |psi+probe|²/2 refer to that fixed reference.
No sampled norm correction is applied. Overlap phase is null below magnitude 1e-6, where its limiting value is unreliable.
Uniform-family blind response tends to 1; vortex-family response tends to .96. Only within-family equality is claimed.
Analytically, the smooth probe gives C=1 for smooth_plus, sinc(4) for smooth_minus, sinc(2) for constant; sinc here means sin(x)/x.
The vortex probe gives C=1 for vortex_right and C=0 for vortex_left by azimuthal orthogonality.

| Probe | State | Blind | Re C | Im C | abs(C)² | Reference interference |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| smooth_plus | constant | 1.000000178 | 0.4546487164 | 5.71916646e-18 | 0.2067054554 | 1.454648716 |
| vortex_right | constant | 1.000000178 | 7.298608611e-07 | -8.718633046e-07 | 1.292842499e-12 | 1.000000732 |
| smooth_plus | global | 1.000000178 | 0.2273243582 | 0.3937373382 | 0.2067054554 | 1.227324358 |
| vortex_right | global | 1.000000178 | 1.119986201e-06 | 1.961463947e-07 | 1.292842499e-12 | 1.000001122 |
| smooth_plus | smooth_plus | 1.000000178 | 1 | -5.528313717e-20 | 1 | 2 |
| vortex_right | smooth_plus | 1.000000178 | -3.996094524e-07 | 4.773578586e-07 | 3.875582396e-13 | 0.9999996029 |
| smooth_plus | smooth_minus | 1.000000178 | -0.1892006289 | -1.029992064e-18 | 0.03579687797 | 0.8107993711 |
| vortex_right | smooth_minus | 1.000000178 | -2.080322918e-07 | 2.485072602e-07 | 1.050332928e-13 | 0.9999997945 |
| smooth_plus | mixed_plus | 1.000000178 | 0.9837616728 | -5.961616325e-09 | 0.9677870289 | 1.983761673 |
| vortex_right | mixed_plus | 1.000000178 | -3.994245451e-07 | 4.774526961e-07 | 3.875010442e-13 | 0.9999996031 |
| smooth_plus | mixed_minus | 1.000000178 | -0.1933874545 | -3.887965738e-09 | 0.03739870756 | 0.8066125455 |
| vortex_right | mixed_minus | 1.000000178 | -2.075948782e-07 | 2.487375822e-07 | 1.049660183e-13 | 0.9999997949 |
| smooth_plus | vortex_right | 0.960000006 | -3.996094524e-07 | -4.773578586e-07 | 3.875582396e-13 | 0.9999996029 |
| vortex_right | vortex_right | 0.960000006 | 1.000000005 | -9.21484615e-20 | 1.00000001 | 2.00000001 |
| smooth_plus | vortex_left | 0.960000006 | -2.080322918e-07 | 2.485072602e-07 | 1.050332928e-13 | 0.9999997945 |
| vortex_right | vortex_left | 0.960000006 | 4.566168769e-09 | 2.554978404e-08 | 6.736413617e-16 | 1.00000001 |

## Convergence

| N | max momentum residual | gradient relative error | smooth circulation | smooth signal | vortex signal |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 500 | 3.36479102e-05 | 0.0014496934 | 0.000559787809 | 0.96420236 | 1.000004 |
| 2000 | 5.68647825e-06 | 0.000363063277 | 0.000139390017 | 0.964203076 | 1.00000025 |
| 10000 | 9.28383002e-07 | 7.26632143e-05 | 2.79350114e-05 | 0.964203122 | 1.00000001 |

## Checks

- matched_amplitude_and_four_momentum: PASS
- amplitude_multipoles_match: PASS
- continuum_norm_and_balanced_momentum: PASS
- global_phase_has_no_gradient: PASS
- global_phase_projectively_equivalent: PASS
- numeric_gradients_match_analytic: PASS
- gradient_integrals_match: PASS
- current_integrals_match: PASS
- opposite_currents: PASS
- oriented_current_moment: PASS
- smooth_vector_moment: PASS
- vortex_weighted_gradient_finite: PASS
- analytic_density_powers: PASS
- smooth_circulation_zero: PASS
- winding_integer_and_globally_compensated: PASS
- sphere_reconstructed_winding_agrees: PASS
- gradient_line_integrals_agree: PASS
- branch_and_orientation_checks: PASS
- loop_sampling_resolved: PASS
- zeros_at_both_cores: PASS
- blind_response_equal: PASS
- analytic_overlaps_match: PASS
- global_phase_overlap_magnitude_invariant: PASS
- phase_sensitive_signals_finite: PASS
- phase_sensitive_signals_stable: PASS
- gradients_improve: PASS
- smooth_circulation_improves: PASS
- norm_and_momentum_improve: PASS

## Answers and limitations

A. Yes: phase adds information absent from rho.
B. Yes: conjugate pairs have the same rho,E,p,M with opposite gradient/current; vortex charges reverse.
C. No: a globally smooth, nonvanishing scalar field on S² cannot have nonzero closed-loop winding.
D. Zeros or singular/undefined phase structure are required; here the smooth complex field vanishes at both poles, with total signed charge zero.
E. Yes: the fixed overlaps distinguish pairs that the amplitude-only detector cannot. These are transparent mathematical measurements, not simulated dynamics.
F. Scalar phase supplies interference and defect circulation, but fails the desired defect-free global winding criterion. It does not establish what additional degree of freedom, if any, yields the eventual rotational state.
Global phase is quotiented for intrinsic diagnostics; a reference can measure relative phase. Phase gradients, winding, and reference phase are distinct.
The proposed motivation chi~Omega*tau (or delta chi~Omega*delta tau) is untested. Generating chi from accumulated local progression remains open.
No particle-spin identification or later-experiment algebra is implemented. Experiment 06 is untouched.

## Evidence

[Full measurements, conventions and provenance](summary.json)

- [pairs.csv](pairs.csv)
- [responses.csv](responses.csv)
- [loops.csv](loops.csv)
- [loop_refinement.csv](loop_refinement.csv)
- [convergence.csv](convergence.csv)
- [states.csv](states.csv)
- [angular_power.csv](angular_power.csv)
- [rho_coefficients.csv](rho_coefficients.csv)
- [figures/01_same_amplitude_different_phase.png](figures/01_same_amplitude_different_phase.png)
- [figures/02_directional_phase_current.png](figures/02_directional_phase_current.png)
- [figures/03_smooth_zero_circulation.png](figures/03_smooth_zero_circulation.png)
- [figures/04_defects_quantized_winding.png](figures/04_defects_quantized_winding.png)
- [figures/05_opposite_handedness.png](figures/05_opposite_handedness.png)
- [figures/06_phase_sensitive_interaction.png](figures/06_phase_sensitive_interaction.png)
