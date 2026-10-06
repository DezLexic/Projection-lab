# Experiment 04: hidden angular structure and controlled interactions

**PASS**, finest N=10,000. Parts 1–3 only; no time evolution.

c=1; E=A, p=B. K_low(mu)=1+0.25*mu; K_quad(mu)=1+0.25*mu+0.5*P2(mu).
P2(mu)=(3*mu^2-1)/2. Primary probe: sigma_a=1+0.6*P2(n dot a).
Fixed axes: z, x. Supplementary probe: 1+0.3*n_x+0.6*P2(n_z), testing a nonzero dipole coupling.
Sweeps: a=(sin(theta),0,cos(theta)) and a=(0,sin(theta),cos(theta)), theta=0..180 degrees.

## Measured target moments

| State | A | Bx | By | Bz | M | L2 norm |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 12.566370614 | 7.488663388e-06 | 8.945665066e-06 | -5.290906602e-17 | 12.566370614 | 3.544907702 |
| B | 12.566370564 | 1.348083375e-05 | 1.610367796e-05 | -2.896988205e-16 | 12.566370564 | 3.764952307 |
| C | 12.566370630 | 7.484702830e-06 | 8.948061857e-06 | -1.350507964e-07 | 12.566370630 | 3.619742503 |
| D | 12.566370579 | 1.347687319e-05 | 1.610607475e-05 | -1.350507927e-07 | 12.566370579 | 3.835496197 |
| E | 12.566374359 | 2.094402611e+00 | 8.892153723e-06 | 6.465165939e-07 | 12.390611051 | 3.689657933 |
| F | 12.566374308 | 2.094408603e+00 | 1.605016662e-05 | 6.465165939e-07 | 12.390609987 | 3.901548015 |
| G | 12.566374374 | 2.094402607e+00 | 8.894550514e-06 | 5.114658172e-07 | 12.390611068 | 3.761614127 |

## Measured fixed-probe responses

| Probe | State | R_low | R_quad | Analytic R_quad |
| --- | --- | ---: | ---: | ---: |
| z | A | 157.913669944 | 157.913669896 | 157.913670417 |
| z | B | 157.913669312 | 159.429640286 | 159.429641653 |
| z | C | 157.913670136 | 157.913670131 | 157.913670417 |
| z | D | 157.913669504 | 159.429640521 | 159.429641653 |
| z | E | 157.913723271 | 157.913726047 | 157.913670417 |
| z | F | 157.913722639 | 159.429696437 | 159.429641653 |
| z | G | 157.913723463 | 157.913726282 | 157.913670417 |
| x | A | 157.913670871 | 157.913670916 | 157.913670417 |
| x | B | 157.913670239 | 157.155684714 | 157.155684799 |
| x | C | 157.913671063 | 158.671656734 | 158.671656035 |
| x | D | 157.913670431 | 157.913670532 | 157.913670417 |
| x | E | 157.913720665 | 157.913719296 | 157.913670417 |
| x | F | 157.913720034 | 157.155733094 | 157.155684799 |
| x | G | 157.913720858 | 158.671705114 | 158.671656035 |
| z_dipole_x | A | 157.913700528 | 157.913700481 | 157.913670417 |
| z_dipole_x | B | 157.913701779 | 159.429675012 | 159.429641653 |
| z_dipole_x | C | 157.913700719 | 157.913700712 | 157.913670417 |
| z_dipole_x | D | 157.913701970 | 159.429675244 | 159.429641653 |
| z_dipole_x | E | 158.571727494 | 158.571730271 | 158.571644044 |
| z_dipole_x | F | 158.571728745 | 160.087704802 | 160.087615280 |
| z_dipole_x | G | 158.571727685 | 158.571730502 | 158.571644044 |

## Convergence (raw absolute differences)

| N | max delta A | max norm(delta B) | max delta abs(B) | max delta M | max delta R_low | max delta R_quad | AB z signal |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 500 | 7.2113445e-05 | 0.00034066073 | 0.00034062901 | 7.2129523e-05 | 0.00094084594 | 1.5164317 | 1.5156346 |
| 2000 | 4.7706987e-06 | 5.7149378e-05 | 5.7148046e-05 | 4.7711537e-06 | 6.2766109e-05 | 1.516004 | 1.5159501 |
| 10000 | 6.5566862e-08 | 9.3367375e-06 | 9.3350551e-06 | 1.0800402e-06 | 1.4419232e-06 | 1.5159748 | 1.5159704 |

## Checks

- experiment03_precondition: PASS
- low_control_blind: PASS
- all_responses_match_analytic: PASS
- tensor_and_harmonics_agree: PASS
- probe_modes_match: PASS
- probes_nonnegative: PASS
- finite_quad_signal: PASS
- quad_signal_matches_prediction: PASS
- quad_signal_stable_under_refinement: PASS
- A_residual_shrinks: PASS
- B_vector_residual_shrinks: PASS
- B_magnitude_residual_shrinks: PASS
- M_residual_shrinks: PASS
- four_momentum_residual_shrinks: PASS
- R_low_residual_shrinks: PASS

## Analytic explanation

The addition theorem gives eigenvalue 4*pi*c_l/(2*l+1) for Y_lm. A missing Legendre term has zero eigenvalue.
For rho=1+d*n_x+alpha*q_z+beta*q_xy and sigma=1+h*n_x+epsilon*P2(n dot a):

```text
R_low = (4*pi)^2 * (1 + 0.25*d*h/9)
R_quad - R_low = (4*pi)^2 * 0.5*0.6/25 * [alpha*P2(a_z) + beta*(a_x^2-a_y^2)]
```

This follows from spherical-harmonic orthogonality and the [NIST addition theorem](https://dlmf.nist.gov/14.30#E9).
Measured tensor and harmonic contractions use the same uncorrected quadrature and agree independently.

## Six research answers

1. The groups have exactly equal continuum E,p,M; measured residuals approach those targets.
2. An l<=1 kernel cannot distinguish members of either matched group in the continuum.
3. An l=2 kernel can distinguish them when the probe overlaps their differing quadrupole components.
4. The signal converges to a finite value; AB with the z probe tends to (4*pi)^2*0.0096.
5. Harmonic eigenvalues predict both zero responses to absent modes and finite quadrupole contrasts.
6. The minimum addition is a nonzero l=2 kernel coefficient AND probe l=2 overlap with the state difference.

## Limitations and expected degeneracies

A z probe cannot separate A/C, B/D, or E/G. The x probe and orientation sweeps expose q_xy.
The primary even probe has no continuum dipole, so rest/moving counterparts share responses; the supplementary dipole probe tests c1 explicitly.
The isotropic sweep is flat analytically but retains small finite-grid orientation ripple; no sample or moment corrections are applied.
This verifies operational distinguishability in a mathematical interaction model. It does not demonstrate time trajectories, a fundamental interaction, spin, hidden variables, or particle substructure.
Part 4 is omitted: a conservative evolution needs an additional justified generator beyond this response functional.

## Figures

- [01_low_order_control.png](figures/01_low_order_control.png)
- [02_quadrupole_probe.png](figures/02_quadrupole_probe.png)
- [03_orientation_signatures.png](figures/03_orientation_signatures.png)
- [04_convergence.png](figures/04_convergence.png)

## Machine-readable evidence

[Complete summary and provenance](summary.json)

- [states.csv](states.csv)
- [pairs.csv](pairs.csv)
- [angular_power.csv](angular_power.csv)
- [coefficients.csv](coefficients.csv)
- [responses.csv](responses.csv)
- [orientation_sweep.csv](orientation_sweep.csv)
- [convergence.csv](convergence.csv)
- [probes.csv](probes.csv)
- [probe_coefficients.csv](probe_coefficients.csv)
- [probe_power.csv](probe_power.csv)

Full target/probe harmonics, angular powers, norms, response errors, and pair residuals are retained in JSON and linked CSV tables.

Each response references the target and probe records by (sample_count,label) and (sample_count,probe); these store their moments and modes once.
