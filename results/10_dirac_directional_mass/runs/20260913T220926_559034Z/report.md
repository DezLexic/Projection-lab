# Experiment 10 — Dirac Directional-Mass Equivalence

**PASS**: 31/31 declared checks passed.

## Analytic equivalence before numerical testing

**ESTABLISHED DIRAC PHYSICS.** In natural units c=hbar=1, the standard equation is `(i gamma^mu partial_mu - m) psi = 0`. Its directional form is `[i gamma^mu partial_mu - sqrt(A^2-|B|^2)] psi = 0`. For a fixed invariant `A^2-|B|^2=m^2` and `m>=0`, the nonnegative square root equals m. The equations and Hamiltonians are algebraically identical before any numerical test.

**PROJECT INTERPRETATION.** Only the scalar invariant is supplied to standard free Dirac. No gamma, alpha, beta, spin operator or spinor component depends on the full rho. This tests compatibility / reparameterization, not a derivation of Dirac, spin, spin-1/2, Pauli matrices, 4pi behavior, or antiparticles.

## Convention and method

Dirac basis, eta=diag(+1,-1,-1,-1): beta=gamma^0=diag(I2,-I2), alpha_i=[[0,sigma_i],[sigma_i,0]], gamma^i=[[0,sigma_i],[-sigma_i,0]]. sigma_x=[[0,1],[1,0]], sigma_y=[[0,-i],[i,0]], sigma_z=diag(1,-1). Sigma_i=diag(sigma_i,sigma_i); physical S_i=Sigma_i/2.

H=alpha.p+beta*m. NumPy inverse FFT uses exp(+ikx); -i partial_x maps to +k. This is one spatial dimension plus time, retaining a four-component spinor. Each Fourier mode uses U=cos(Et)I-i t sinc(Et/pi)H, E=sqrt(k^2+m^2), with U=I when E=0. Observation times are not integration steps. N_x=512, periodic length=120, t=0..20 at 61 times. Momentum sweep k=-4..4 has 81 points and three additional non-axis momenta. Both signed branches are doubly degenerate for E>0.

Numerical eigenspinors are orthonormal columns of eigh, sorted by eigenvalue; the first/last two span negative/positive energy. Only their projectors VV^dagger are compared, including an independent (I +/- H/E)/2 check. No basis phase or unitary rotation within a degenerate subspace is interpreted physically.

All packets are prepared once using ordinary m=1 and reused byte-for-byte in every directional evolution: positive projected, negative projected, mixed (weights .64/.36), generic localized four-component, and initially Sigma_z=+1. The envelope is exp(-x^2/(4*3^2)+1.2ix); generic components have additional momentum offsets (0,-.3,.2,-.5). Initial projection uses a common upper z-up seed.

Field L2 is sqrt(dx sum_x,a |delta psi_a|^2); Linf is the largest component magnitude. Matrix residuals are Frobenius norms; Clifford residuals are maximum absolute entries. Density=psi^dagger psi, j_i=psi^dagger alpha_i psi, and normalized <Sigma_i> are tested on all three axes. Norm and energy are spatial integrals; absolute energy drift is also scaled by max(1,sqrt(<H^2>)) because positive and negative energy can cancel.

## Gamma-matrix calibration

| Check | Max entry residual |
|---|---:|
| clifford | 0 |
| alpha_square | 0 |
| beta_square | 0 |
| alpha_beta | 0 |
| alpha_anticommutator | 0 |
| hermiticity | 0 |

## Directional states

Target m=1. Experiment 09 construction is reused unchanged, including deterministic seed 90210. A=integral rho dOmega, B=integral rho n dOmega. Positive densities are rescaled once and independently reintegrated. Full moments below use N=10000; states.csv records all three sphere resolutions and unrescaled continuum controls.

| Family | A | Bx | By | Bz | m_rho |
|---|---:|---:|---:|---:|---:|
| isotropic | 1.000000000000431 | 5.95928898e-07 | 7.11873407e-07 | 5.21772296e-18 | 0.9999999999999998 |
| dipole | 1.014185200926168 | 0.169031422 | 7.17652559e-07 | 5.2177944e-08 | 1 |
| qz | 1.000000000001397 | 1.07277067e-06 | 1.28148998e-06 | 2.00848452e-17 | 1 |
| qxy | 1.000000000000431 | 5.95613726e-07 | 7.12064137e-07 | -1.07470002e-08 | 1 |
| mixed | 1.003490480519683 | 0.0836250231 | 9.45017389e-07 | 1.94281951e-08 | 1 |
| random | 1.000366797661452 | 0.0240537763 | -0.0108477182 | -0.00612149633 | 1 |

## Spectrum, projectors, evolution, observables and rest phase

Maxima include all families, packets, times and sphere resolutions where applicable.

| Measurement | Maximum |
|---|---:|
| Matched mass error | 6.66134e-16 |
| Signed energy spectrum difference | 1.77636e-15 |
| Spectrum/degeneracy error against analytic branches | 1.77636e-15 |
| Positive-energy projector difference | 1.12732e-15 |
| Negative-energy projector difference | 1.28273e-15 |
| H squared minus (p squared + m_rho squared) I | 5.02434e-15 |
| H squared using directly integrated A squared - B squared | 5.02434e-15 |
| Full spinor L2 difference | 1.04431e-14 |
| Full spinor Linf difference | 2.96088e-15 |
| Component 1 Linf difference | 2.93698e-15 |
| Component 2 Linf difference | 1.00266e-15 |
| Component 3 Linf difference | 9.03791e-16 |
| Component 4 Linf difference | 2.96088e-15 |
| Density Linf difference | 3.05311e-16 |
| Current Linf difference (all axes) | 2.77122e-16 |
| Spin expectation difference (all axes) | 2.69229e-15 |
| Energy expectation difference | 2.44249e-15 |
| Exact-invariant spinor L2 difference | 0 |
| Rest positive-energy phase error | 1.417e-14 |
| Rest negative-energy phase error | 1.417e-14 |
| Norm drift (all runs) | 1.55431e-15 |
| Absolute energy drift (all runs) | 1.9984e-15 |
| Scaled energy drift (all runs) | 1.2754e-15 |
| Massless zero-mode error | 2.22045e-16 |
| Doubled-domain Linf error | 4.86797e-16 |

For qz/qxy, rho L2=0.116538, relative L2=0.388973, higher-angular-power distance=0.00679061; spinor L2=0. Figure 5 compares all pairs. H squared reproduces the same mass shell used by Klein-Gordon; neither theory is derived from the other. At rest, the upper/lower two components acquire exp(-imt)/exp(+imt). This standard temporal phase does not physically cause spin. Negative energy is not negative invariant mass.

## Deliberate mass mismatch

The mixed directional density is scaled by 1, 1.01, 1.02 and 1.05, reintegrated, and compared both with m=1 and ordinary m=1+fraction. The table shows the generic packet; mismatch.csv contains all five packets and all ordinary-control observables.

| Increase | Spectrum | P+ | P- | Spinor L2 | Density Linf | Current Linf | Ordinary same-mass L2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0% | 1.33227e-15 | 5.92027e-16 | 6.91153e-16 | 5.08686e-15 | 1.59595e-16 | 1.38778e-16 | 5.08686e-15 |
| 1% | 0.01 | 0.00497508 | 0.00497508 | 0.132463 | 0.00103469 | 0.0040385 | 0 |
| 2% | 0.02 | 0.00990063 | 0.00990063 | 0.265013 | 0.00206631 | 0.00809554 | 5.18049e-15 |
| 5% | 0.05 | 0.0243848 | 0.0243848 | 0.656718 | 0.00514694 | 0.0202491 | 0 |

## Massless limit

Two equal point beams at +/-theta to z have A=1, |B|=cos(theta), and m^2=sin^2(theta). theta=0 is the exact aligned point measure. A smooth finite sphere density cannot realize a nonzero exact null state. No unresolved sampled delta peak is used. The existing initial packets are reused with massless H. At k=m=0, all four energies vanish; positive/negative projectors are undefined and deliberately excluded there, while the identity propagator is tested.

| Beam angle | m_rho | Spectrum vs +/-abs(k) | Spinor L2 vs massless |
|---|---:|---:|---:|
| 0.3 | 0.29552 | 0.29552 | 0.778065 |
| 0.1 | 0.0998334 | 0.0998334 | 0.11285 |
| 0.03 | 0.0299955 | 0.0299955 | 0.025989 |
| 0.01 | 0.00999983 | 0.00999983 | 0.00866449 |
| 0.003 | 0.003 | 0.003 | 0.0025994 |
| 0 | 0 | 4.44089e-16 | 0 |

## Numerical convergence and conservation

Fixed-continuum normalization measures sphere quadrature error; matching the sampled invariant at each N already reaches roundoff. Exact-target controls remove quadrature entirely. The table takes the worst family and packet, preventing state selection from hiding integration error. The Duhamel bound for normalized identical initial data, ||delta psi(t)||_2 <= |t| |delta m|, is checked on every fixed-continuum state with a roundoff allowance: H differences are exactly beta delta_m.

| Sphere N | Fixed-continuum mass error | Fixed-continuum spinor L2 | Matched spinor L2 |
|---|---:|---:|---:|
| 500 | 1.22789e-05 | 0.000162339 | 1.04431e-14 |
| 2000 | 1.21344e-06 | 1.60429e-05 | 5.65774e-15 |
| 10000 | 2.04045e-07 | 2.69767e-06 | 6.90089e-15 |

| Fourier grid | Worst spinor L2 vs 2048-point reference |
|---|---:|
| 64 | 0.152808 |
| 128 | 7.50046e-16 |
| 256 | 7.27488e-16 |
| 512 | 6.85404e-16 |

Conservation uses all observed times; compare standard, integrated and exact controls:

| Run type | Max norm drift | Max absolute energy drift |
|---|---:|---:|
| standard | 8.88178e-16 | 1.33227e-15 |
| matched | 1.22125e-15 | 1.9984e-15 |
| fixed_continuum | 1.55431e-15 | 1.9984e-15 |
| exact | 8.88178e-16 | 1.33227e-15 |
| mismatch | 1.33227e-15 | 1.55431e-15 |
| massless | 1.11022e-15 | 7.77156e-16 |

## Answers A–J

A. **Yes.** For fixed matched nonnegative mass, sqrt(A^2-|B|^2) can replace m without changing free Dirac predictions.

B. **Yes.** Very different rho states with the same invariant give identical signed energy spectra, up to roundoff here.

C. **Yes.** The same initial spinor gives identical evolution; all four components are checked.

D. **Yes.** Both positive and negative energy branches and their eigenspace projectors remain unchanged.

E. **Yes.** Dirac's built-in spin structure and the measured spin dynamics remain unchanged.

F. **No.** Standard free Dirac sees none of the higher angular information when only m_rho is supplied.

G. **Yes.** Changing the invariant affects Dirac exactly as the corresponding ordinary mass change.

H. **Yes.** The aligned directional null limit reproduces massless Dirac, including the zero mode.

I. **No spin or antiparticle physics was derived from rho.** Dirac retains its already-existing structure.

J. **A compatible representation of invariant mass.** Together with Experiment 09, this supports compatibility with both standard free scalar and standard free spin-1/2 relativistic dynamics when used solely as a mass representation; it supplies no evidence for an additional physical degree of freedom.

## Limitations and next question

Constant free mass only; finite periodic domain, finite momentum/time samples, one spatial dimension with four spinor components, and selected packets. Three off-axis momenta test the matrix algebra beyond the sweep. Exact mode evolution eliminates time integration error, not aliasing or quadrature error; those are separately refined. No interacting, space-dependent-mass, quantum-field vacuum, or stress-energy model is supplied. No literal null constituents or observable hidden modes are established. Whether rho can be physically literal, and whether its second moment Pi_ij can meet stress-energy consistency, remain questions. Implementation stops after Experiment 10.

## Checks and evidence

| Check | Pass |
|---|---|
| gamma_calibration | True |
| nonnegative_states | True |
| distinct_states | True |
| distinct_higher_modes | True |
| matched_mass | True |
| matched_hamiltonians | True |
| signed_spectrum | True |
| spectrum_and_degeneracy | True |
| positive_projectors | True |
| negative_projectors | True |
| projector_calibration | True |
| kg_bridge | True |
| packet_preparation | True |
| spinor_evolution | True |
| observables | True |
| exact_invariant | True |
| rest_phase | True |
| mismatch_sensitive | True |
| mismatch_growth | True |
| mismatch_matches_ordinary | True |
| massless_limit | True |
| aligned_approach | True |
| massless_invariant | True |
| zero_mode | True |
| norm_conservation | True |
| energy_conservation | True |
| sphere_refinement | True |
| finest_sphere | True |
| sphere_error_tracks_mass | True |
| spatial_refinement | True |
| domain_check | True |

Thresholds were declared in TOLERANCES before measurement and are stored in summary.json. The strict JSON includes source hashes, runtime versions, command, timestamp and Git state. CSV tables retain individual observations; arrays.npz retains directional densities, initial packets, standard fields, and representative directional fields. Earlier results are preserved.

## Figures

- [figures/01_directional_states.png](figures/01_directional_states.png)
- [figures/01_directional_states.svg](figures/01_directional_states.svg)
- [figures/02_energy_spectrum.png](figures/02_energy_spectrum.png)
- [figures/02_energy_spectrum.svg](figures/02_energy_spectrum.svg)
- [figures/03_kg_bridge.png](figures/03_kg_bridge.png)
- [figures/03_kg_bridge.svg](figures/03_kg_bridge.svg)
- [figures/04_wave_packet.png](figures/04_wave_packet.png)
- [figures/04_wave_packet.svg](figures/04_wave_packet.svg)
- [figures/05_hidden_structure.png](figures/05_hidden_structure.png)
- [figures/05_hidden_structure.svg](figures/05_hidden_structure.svg)
- [figures/06_observables.png](figures/06_observables.png)
- [figures/06_observables.svg](figures/06_observables.svg)
- [figures/07_mass_mismatch.png](figures/07_mass_mismatch.png)
- [figures/07_mass_mismatch.svg](figures/07_mass_mismatch.svg)
- [figures/08_massless_limit.png](figures/08_massless_limit.png)
- [figures/08_massless_limit.svg](figures/08_massless_limit.svg)
- [figures/09_convergence.png](figures/09_convergence.png)
- [figures/09_convergence.svg](figures/09_convergence.svg)
