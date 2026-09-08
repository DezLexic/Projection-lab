# Experiment 03: angular information loss

Outcome: **PASS** at finest N=10,000.

The moment map is analytically many-to-one. This run tests its numerical realization.
Comparisons are within the rest group A–D and the moving group E–G; the groups have different momentum.
Densities are evaluated directly, without clipping, rescaling, or moment corrections.

## Distributions

q_z=(3*n_z^2-1)/2; q_xy=n_x^2-n_y^2; c=1.

| State | Density | Proven global minimum |
| --- | --- | --- |
| A | 1 | 1 |
| B | 1 + 0.8*q_z | 0.6 |
| C | 1 + 0.4*q_xy | 0.6 |
| D | 1 + 0.8*q_z + 0.4*q_xy | 0.2 |
| E | 1 + 0.5*n_x | 0.5 |
| F | 1 + 0.5*n_x + 0.8*q_z | 0.1 |
| G | 1 + 0.5*n_x + 0.4*q_xy | 0.521875 |

## Integrated quantities

| State | A=E | Bx | By | Bz | M |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 12.566370614 | 7.488663388e-06 | 8.945665066e-06 | -5.290906602e-17 | 12.566370614 |
| B | 12.566370564 | 1.348083375e-05 | 1.610367796e-05 | -2.896988205e-16 | 12.566370564 |
| C | 12.566370630 | 7.484702830e-06 | 8.948061857e-06 | -1.350507964e-07 | 12.566370630 |
| D | 12.566370579 | 1.347687319e-05 | 1.610607475e-05 | -1.350507927e-07 | 12.566370579 |
| E | 12.566374359 | 2.094402611e+00 | 8.892153723e-06 | 6.465165939e-07 | 12.390611051 |
| F | 12.566374308 | 2.094408603e+00 | 1.605016662e-05 | 6.465165939e-07 | 12.390609987 |
| G | 12.566374374 | 2.094402607e+00 | 8.894550514e-06 | 5.114658172e-07 | 12.390611068 |

## All matched-group pair distances

The Q difference is the Euclidean norm of component differences, a numerical diagnostic.
Sampled maxima are lower bounds on the maximum over the whole sphere.

| Pair | L2 distance | Analytic L2 | Sampled max | Analytic max | Normalized inner product | Q difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AB | 1.268264704 | 1.268264735 | 0.799760 | 0.800000 | 0.941554 | 9.335190e-06 |
| AC | 0.732232986 | 0.732232986 | 0.399817 | 0.400000 | 0.979326 | 1.359937e-07 |
| AD | 1.464465953 | 1.464465973 | 0.799840 | 0.800000 | 0.924237 | 9.335394e-06 |
| BC | 1.464465937 | 1.464465973 | 0.799835 | 0.800000 | 0.922089 | 9.336968e-06 |
| BD | 0.732232986 | 0.732232986 | 0.399817 | 0.400000 | 0.981608 | 1.359937e-07 |
| CD | 1.268264704 | 1.268264735 | 0.799760 | 0.800000 | 0.943748 | 9.335190e-06 |
| EF | 1.268264704 | 1.268264735 | 0.799760 | 0.800000 | 0.945691 | 9.335190e-06 |
| EG | 0.732232986 | 0.732232986 | 0.399817 | 0.400000 | 0.980871 | 1.359937e-07 |
| FG | 1.464465937 | 1.464465973 | 0.799835 | 0.800000 | 0.927601 | 9.336968e-06 |

## Measured angular power

Complex orthonormal harmonics with Condon–Shortley convention. Every analytic power above l=2 is zero.
Small measured higher-order powers are quadrature leakage. The m-resolved coefficients are in coefficients.csv.

| State | P0 | P1 | P2 | P3 | P4 | P5 | P6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 1.256637e+01 | 3.249268e-11 | 3.409974e-12 | 4.553002e-10 | 2.088887e-11 | 1.791529e-09 | 6.543659e-11 |
| B | 1.256637e+01 | 1.052956e-10 | 1.608495e+00 | 1.475443e-09 | 6.784397e-11 | 5.805613e-09 | 2.125168e-10 |
| C | 1.256637e+01 | 3.249311e-11 | 5.361652e-01 | 4.552554e-10 | 2.090373e-11 | 1.791328e-09 | 6.548141e-11 |
| D | 1.256637e+01 | 1.052929e-10 | 2.144660e+00 | 1.475354e-09 | 6.786934e-11 | 5.805238e-09 | 2.125953e-10 |
| E | 1.256638e+01 | 1.047205e+00 | 8.590211e-12 | 4.533516e-10 | 2.852925e-11 | 1.783345e-09 | 7.260166e-11 |
| F | 1.256638e+01 | 1.047211e+00 | 1.608501e+00 | 1.471739e-09 | 7.323823e-11 | 5.790546e-09 | 2.132513e-10 |
| G | 1.256638e+01 | 1.047205e+00 | 5.361652e-01 | 4.532078e-10 | 2.863111e-11 | 1.782985e-09 | 7.277994e-11 |

## Convergence

| N | Max pair Q difference / (4*pi) | Max relative L2 error | Min L2 / sqrt(4*pi) |
| --- | ---: | ---: | ---: |
| 100 | 2.550062e-04 | 2.909781e-04 | 2.065588e-01 |
| 500 | 2.770966e-05 | 2.685901e-05 | 2.065591e-01 |
| 2,000 | 4.563621e-06 | 1.776851e-06 | 2.065591e-01 |
| 10,000 | 7.430123e-07 | 2.500000e-08 | 2.065591e-01 |

## Checks

- PASS: positive_without_clipping
- PASS: finest_moments_match_analytic
- PASS: finest_pair_four_momenta_match
- PASS: finest_pair_masses_match
- PASS: nontrivial_distances
- PASS: l2_matches_analytic
- PASS: sampled_max_respects_analytic_bound
- PASS: coefficients_match_analytic
- PASS: powers_match_analytic
- PASS: separation_exceeds_numerical_residual
- PASS: moment_differences_converge
- PASS: l2_error_converges

## Figures

- [different_states_same_four_momentum](figures/different_states_same_four_momentum.png)
- [moving_states_same_four_momentum](figures/moving_states_same_four_momentum.png)
- [integrated_quantities](figures/integrated_quantities.png)
- [angular_mode_power](figures/angular_mode_power.png)
- [distance_vs_moment_convergence](figures/distance_vs_moment_convergence.png)

## Interpretation

Distinct directional states share E, p, and M within the declared numerical targets, while their full-state distances stay finite. Higher angular modes encode information discarded by Q.
This identifies a known property of a representation; it establishes no new physical observable or particle structure.

Relative errors at a zero reference are null. Finite grids are not exactly isotropic and are not nested.
No guaranteed monotonic convergence rate is assumed. All tolerances and provenance are in summary.json.
