# Experiment 08 — Stable Directional Modes

The sphere is an effective directional state space. This experiment makes no claim about literal particle interior structure.

**Status: PASS-B, PASS-C.** No nontrivial stable angular pattern or qualifying mass gap was found.

## Equations, assumptions and numerical method

`rho_t = D Delta_S2 rho` is the smoothness-only negative control. It conserves A and preserves positivity. B and M are not conserved: the continuum dipole decays at 2D, so M approaches A.

`rho_t = D Delta_S2 rho + a rho - b rho^3`, with D,a,b>0, adds one standard local growth/saturation term to test whether an amplitude preference also stabilizes angular structure. It preserves positivity but does not conserve A: dA/dt = a A - b integral(rho^3). No coefficient was fit to a mass spacing.

Main D=0.2, a=b=1. Radius=1; c=1; dOmega weights sum to 4π. Primary initial A=4π. The 27-point parameter grid uses D={0.16,0.2,0.24}, a,b={0.8,1,1.2}, with all eleven initial patterns at N=512.

The local finite-volume grid uses z=cos(theta) and periodic phi, with N=16×32=512, 32×64=2048, 70×140=9800. Neighbor face fluxes use (1-z_face²)/dz²; azimuth rates use 1/[(1-z_mid²)dphi²]. Polar face flux is zero. The symmetric matrix has nonnegative off-diagonal entries and zero row/column sums. The midpoint polar approximation is checked by zonal and sectoral harmonic decay, not assumed rotationally exact.

Diffusion uses backward Euler: (I-dt D L)rho_next=rho. Its M-matrix inverse preserves nonnegativity and constants. The cubic reaction uses its exact scalar positive flow in two half steps around diffusion. Overall time accuracy is first order; dt=0.05 for main runs, dt=0.002 for decay calibration. Separate dt={0.1,0.05,0.025,0.0125} comparisons use dt=0.00625 at t=1 as reference. No density clipping, timestep renormalization, or mass normalization is performed.

## Initial conditions and stability

Isotropic, dipole (1+0.5 n_x), q_z (1+0.8 q_z), q_xy (1+0.4 q_xy), mixed l=2 (1+0.8 q_z+0.4 q_xy), l=3 (1+0.5 P_3(n_z)), mixed low order (1+0.5 n_x+0.8 q_z), deterministic random seeds 1–3, and rotated q_z (axis x). Here q_z=(3n_z²−1)/2 and q_xy=n_x²−n_y². Random fields are bounded sums of directional polynomials of degrees 1–4. Only the primary initial fields are normalized to A=4π.

Convergence requires five consecutive diagnostic intervals (each 0.5 time units) with weighted L2 field-change rate <1e-7, semidiscrete RHS L2 <1e-7, relative RHS L2/||rho|| <1e-7 for positive states, and every A, B component, |B|, M, L2, anisotropy, raw/centered P_l derivative <1e-7. The maximum horizon is 80. Exact zero is checked separately: stationary does not imply stable. Small positive starts from 1e-8 to 0.1 demonstrate departure from cubic vacuum. No periodic states are asserted.

Both rules are gradient flows. Diffusion decreases the Dirichlet energy; cubic reaction-diffusion decreases integral[D|grad rho|²/2 − a rho²/2 + b rho⁴/4]. A nonstationary exact periodic orbit cannot dissipate energy and recur.

## Final stable families and invariant masses

All primary states converge to the same isotropic shape. Complete-link clustering is applied separately to mass, P_0..P_6, and full weighted L2 state distance (absolute thresholds 1e-5). All ordered pair distances are saved. Rotational invariance of P_l is necessary but not sufficient for equivalence; the explicit q_z→q_x control is a known analytic rotation, with quadrature errors measured. Final isotropic states need no alignment.

| Rule / representative at finest N | A | Bx | By | Bz | M | Full L2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| diffusion | 12.5663706144 | -6.54e-15 | -1.25e-14 | -2.19e-13 | 12.5663706144 | 3.54490770181 |
| cubic | 12.5663706144 | -2.14e-15 | -2.98e-15 | -2.15e-14 | 12.5663706144 | 3.54490770181 |

Continuum families: diffusion has rho=c for every c≥0, A=M=4πc, B=0, ||rho||₂=√(4π)c. Cubic has one stable nonnegative positive state rho=√(a/b), A=M=4π√(a/b), B=0, ||rho||₂=√(4πa/b). Its vacuum has A=B=M=0 but is unstable for a>0.

For a positive stationary cubic solution, the minimum satisfies rho_min≥√(a/b), while the maximum satisfies rho_max≤√(a/b). The strong maximum principle makes any nonzero nonnegative stationary solution positive on the connected sphere; therefore it is constant. The same extrema argument holds for the connected positive-weight grid. This rules out hidden positive stationary angular families for this particular equation, beyond the finite set of starts.

### Harmonic powers

Continuum isotropic P0=4πc² and P_l=0 for l>0. Raw midpoint quadrature can give small even-degree leakage for a constant; it is retained and separately compared to mean-subtracted power. This is quadrature error, not persistent angular structure.

| N | P0 (diffusion isotropic) | P1 | P2 | P3 | P4 | P5 | P6 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | 12.566 | 4.4475e-29 | 0.00023968 | 3.8006e-30 | 0.0047479 | 1.7244e-30 | 0.028894 |
| 2048 | 12.566 | 1.1932e-28 | 1.498e-05 | 4.4394e-29 | 0.00029889 | 1.7321e-30 | 0.0018825 |
| 9800 | 12.566 | 1.1898e-26 | 6.5423e-07 | 1.4837e-28 | 1.3078e-05 | 1.0657e-28 | 8.311e-05 |

### Scale, parameter and resolution controls

Scale factors 0.25,0.5,0.75,1,1.25,1.5,2 multiply an actually evolved rho_star. Diffusion retains the scaled copies; cubic returns every positive scaled start to its preferred amplitude. Neither selects multiple angular families.

| Starting multiplier | Diffusion final M | Cubic final M |
| ---: | ---: | ---: |
| 0.25 | 3.141592654 | 12.56637061 |
| 0.5 | 6.283185307 | 12.56637061 |
| 0.75 | 9.424777961 | 12.56637061 |
| 1 | 12.56637061 | 12.56637061 |
| 1.25 | 15.70796327 | 12.56637061 |
| 1.5 | 18.84955592 | 12.56637061 |
| 2 | 25.13274123 | 12.56637061 |

All 297 parameter-grid runs converged: True. Observed positive masses range from 10.26039864 to 15.39059796. They track the continuous coefficient scale 4π√(a/b); D changes relaxation, not the constant equilibrium.

| N | Max main absolute mass error | Max diffusion A drift | Max decay relative error | Max final anisotropy L2 |
| ---: | ---: | ---: | ---: | ---: |
| 512 | 1.294e-10 | 1.444e-12 | 0.05013 | 4.702e-08 |
| 2048 | 1.293e-10 | 5.125e-12 | 0.02432 | 5.177e-08 |
| 9800 | 1.292e-10 | 4.352e-12 | 0.01124 | 4.959e-08 |

Conservation is exact algebraically; accumulated solver roundoff need not decrease with N. Mass errors likewise reach the stopping/roundoff floor. Angular decay and rotation/quadrature errors refine. No nonzero gap is plotted versus N because none qualifies at any tested N. Final state arrays permit direct inspection; convergence to the same analytic constant supplies a common-grid-independent shape reference.

## Plain answers


A. Directional mass alone has **no gap**: M=4πc can approach zero continuously.

B. The simplest dynamics selects **isotropy**, retaining the conserved amplitude.

C. **No multiple angular shape families** were found for either rule; diffusion has a continuous amplitude family.

D. **No discrete angular mass spectrum**. Cubic has one positive attractor at a fixed, chosen coefficient scale.

E. Arbitrary amplitude scaling **survives diffusion**, and **does not survive cubic reaction** at fixed a,b.

F. Diffusion has **no smallest nonzero stable mass**. Cubic has one positive stable mass at fixed coefficients, but its zero equilibrium is unstable; this is classified as **single attractor**, not a qualifying mass gap.

G. **No qualifying apparent gap** exists to survive refinement. The cubic single-attractor mass converges across N.

H. Relaxation and amplitude selection follow the **chosen dynamics in the continuum**. Discrete Laplacian decay rates are not mass levels; finite-grid leakage is measured.

I. **Yes**, any assigned m=M[rho] can enter `(Box+m²)phi=0` and `(i gamma^mu partial_mu−m)psi=0` in c=hbar=1, without modifying those standard equations. This is parameter assignment, not a derivation of either field equation.

## Interpretation and limitations

PASS-B applies to the continuous isotropic amplitude family of diffusion; PASS-C applies to one isotropic attractor at fixed A (diffusion) or fixed a,b (cubic). PASS-A is not supported. PASS-D is not established: the one added nonlinearity also fails to support stable angular structure. The tested rules provide no claim about the Standard Model, Yang–Mills, physical momenta of directional arrows, or literal particle substructure. Stable directional patterns must precede mass assignment; no target spectrum was used to design the rule. Implementation stops after Experiment 08.

## Verification

- all_runs_converged: PASS
- positivity: PASS
- original_invariant_reused: PASS
- diffusion_conserves_A: PASS
- isotropic_finals: PASS
- sustained_stationarity: PASS
- continuum_baseline: PASS
- continuous_diffusion_scaling: PASS
- cubic_amplitude_selection: PASS
- vacuum_stability: PASS
- decay_calibrated: PASS
- decay_refines: PASS
- temporal_refines: PASS
- rotations_refine: PASS
- harmonic_reuse: PASS

## Artifacts

Full measurements: final_states.csv, trajectories.csv, baseline.csv, scaling.csv, vacuum_scan.csv, parameters.csv, pairs.csv, decay_rates.csv, decay_traces.csv, rotations.csv, time_refinement.csv. Raw and mean-subtracted spectra through l=6 are recorded. states.npz stores primary initial densities, directions, and every final ensemble; column order follows the matching CSV rows (primary initial order follows final_states.csv). summary.json retains parameters, checks, source hashes and compact results.

- [01_continuous_mass](figures/01_continuous_mass.png) (also SVG)
- [02_surface_diffusion](figures/02_surface_diffusion.png) (also SVG)
- [03_stable_patterns](figures/03_stable_patterns.png) (also SVG)
- [04_initial_to_final](figures/04_initial_to_final.png) (also SVG)
- [05_stable_mass_values](figures/05_stable_mass_values.png) (also SVG)
- [06_scaling_test](figures/06_scaling_test.png) (also SVG)
- [07_resolution_convergence](figures/07_resolution_convergence.png) (also SVG)
- [08_decay_and_time_calibration](figures/08_decay_and_time_calibration.png) (also SVG)
