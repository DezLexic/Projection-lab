# Experiment 09 — Klein-Gordon Directional-Mass Equivalence

## Purpose

Verify that the previously calibrated directional invariant can parameterize
the ordinary free Klein-Gordon mass term without altering its dynamics. This
is an equivalence calibration, not a derivation of Klein-Gordon dynamics.

## Original question

Can the usual mass parameter be represented by `(mc)²=A²-|B|²`? Does standard
KG distinguish different effective directional distributions with that same
invariant? The sphere represents directions, not literal particle interiors.

## Assumption

**PROJECT INTERPRETATION:** `rho(n)>=0` is a directional momentum magnitude per
solid angle. `A=integral rho dOmega`, `B=integral rho n dOmega`. Only the fixed
scalar `m_rho²` is passed to KG. There is no coupling to rho itself, its phase,
angular modes, quadrupoles, Pi_ij, or surface derivatives. In particular B is
not supplied as the wave-packet momentum k; this would double-count momentum.

## Standard Klein-Gordon equation

**ESTABLISHED PHYSICS:** metric `(+---)` and natural units `c=hbar=1` give
`Box=partial_t²-nabla²` and `(Box+m²)phi=0`. In 1+1D:

```text
partial_t² phi - partial_x² phi + m² phi = 0
omega(k)² = k² + m²
```

Dimensionally, `Box=c^(-2)partial_t²-nabla²` and
`(Box+m²c²/hbar²)phi=0`, with `omega²=c²k²+m²c⁴/hbar²`.
See [David Tong's classical scalar-field notes](https://www.damtp.cam.ac.uk/user/tong/qft/qfthtml/S1.html)
and [free-field notes](https://www.damtp.cam.ac.uk/user/tong/qft/qfthtml/S2.html).

## Directional mass representation

Use Experiment 01's unchanged invariant. In natural units,
`m_rho²=A²-|B|²`; dimensionally `m_rho=sqrt(A²-|B|²)/c`, with A=E/c
and B in momentum units. Thus the directional equation is
`[Box+(A²-|B|²)/hbar²]phi=0`. No new equation is postulated.

## Analytic equivalence

Substitute `m²=A²-|B|²` into `(Box+m²)phi=0`. If the invariant equals
the target mass squared, the two differential equations are algebraically
identical. Equal initial field and initial time derivative therefore yield
equal free evolution under the same boundary conditions. The numerical work
checks normalization and implementation of this known identity.

## Prediction

Very different rho states with equal invariant mass give equal dispersion,
field evolution, and energy. Exact-invariant controls coincide to machine
precision. Changing the invariant produces precisely the usual mass change.
Aligned directional point measures reproduce the massless limit.

## Method

Target mass **m=1**. Use shared Fibonacci quadrature at **N=500,2000,10000**,
Experiment 01 moment/invariant arithmetic, and Experiment 03 constructors,
weighted full-state distances, orthonormal complex harmonics, and angular power.

Two tracks prevent a circular convergence claim:

1. **Fixed continuum normalization:** all shapes have mean one and known
   dipole vector d, hence `A_shape=4*pi`, `B_shape=4*pi*d/3`. Multiply by
   `m_target/[4*pi*sqrt(1-|d|²/9)]` and keep this function fixed across grids.
   The resulting mass errors measure actual integration convergence.
2. **Matched sampled invariant:** multiply each sampled continuum state once
   by `m_target/m_measured`, then reintegrate A/B from the resulting density.
   This is the primary equal-mass comparison. Its remaining errors are
   roundoff, not an independent quadrature-convergence measurement.

Each matched state also gets a separate exact-invariant run with m_effective=1.
Full-density shapes are never fitted to one another. Raw angular power through
l=6 retains finite-quadrature leakage. An independent Gauss-Legendre/azimuth
product quadrature verifies analytic normalization in the tests.

## Directional states tested

The following shapes are multiplied by their analytic normalization, then
optionally by the sampled mass correction:

| Family | Shape | Global positive lower bound before normalization |
|---|---|---:|
| isotropic | 1 | 1 |
| dipole | 1+0.5 n_x | 0.5 |
| qz | 1+0.8 Q_z | 0.6 |
| qxy | 1+0.4 Q_xy | 0.6 |
| mixed | 1+0.25 n_x+0.35 Q_z+0.15 Q_xy+0.2 P_3(n_z) | 0.05 |
| random | 1+sum a_j P_lj(n dot u_j) | 0.05 |

`Q_z=(3n_z²-1)/2`, `Q_xy=n_x²-n_y²`, `P_3(z)=(5z³-3z)/2`.
Random uses seed 90210, 12 independently generated unit axes, degrees 1..6
twice, and signed coefficients rescaled so `sum |a_j|=0.95`. Since `|P_l|<=1`,
positivity holds everywhere, not just on sample points. Only l=1 contributes
to d. All random parameters are recorded, allowing exact reconstruction.

## Numerical solver

Exact Fourier evolution on periodic `[-60,60)`, 512 points, t=0..20 with 161
observations. Initial real field is `exp(-x²/18)cos(1.2x)`, with sigma=3, x0=0,
k0=1.2 and **partial_t phi(x,0)=0**. Each Fourier mode obeys

```text
phi_hat(t) = phi_hat(0) cos(omega*t) + pi_hat(0) sin(omega*t)/omega
pi_hat(t) = -omega phi_hat(0) sin(omega*t) + pi_hat(0) cos(omega*t)
```

The zero-frequency limit uses `t*sinc(omega*t/pi)`, so massless k=0 admits
linear motion with nonzero initial velocity. Time values are observations,
not numerical steps: there is no timestep or CFL restriction.

Independently compare 64/128/256/512 points with a 2048-point reference at
common x and t; compare 41/81/161 observation schedules at common times;
double the domain to length 240 at the same dx. The horizon and negligible
initial tails avoid periodic wraparound, and the doubled-domain check measures
it explicitly. Exact time integration does not remove spatial aliasing.

## Measurements

Save A, B components, signed mass squared, mass, positivity minimum, density
L2, coefficients and P_l, all 15 pairwise density and field distances, and
field L2/Linf, phase-space L2, and absolute energy differences at every time.
`L2=sqrt(dx*sum |delta phi|²)`; phase-space L2 includes both phi and pi in
the chosen natural units. Linf is a sampled maximum.

Use the consistent energy `E=1/2 integral (|pi|²+|phi_x|²+m²|phi|²)dx`,
evaluated by Parseval. Arrays may be complex; the primary field is real to
roundoff. Each run's energy includes that run's own mass.

Plane waves have k=0,0.5,1.2,3; centered second differences in x and t with
h=0.08,0.04,0.02 independently test residuals. A wave solving m=1 placed
in an m=1.05 equation is a residual sensitivity control.

Mismatch amplitudes are actually rescaled and reintegrated for mass changes
0,0.1%,0.5%,1%,2%,5%, then compared with ordinary KG using that changed mass.
Two equal analytic point beams with half-angles 0.3,0.1,0.03,0.01,0.003,0
have A=1, |B|=cos(theta), m²=sin²(theta). This positively weighted point-measure
sequence approaches one exactly aligned beam. The finite-angle discrepancy is
the known nonzero mass, not unresolved sphere quadrature. A separate massless
constant mode with nonzero pi tests the solver's zero-frequency branch.

Optional Lorentz check: apply the existing analytic boost at rapidity 0.7
along (1,2,3)/sqrt(14) to the total four-vector only. No full-rho boost.

## Results

Run from the repository root:

```powershell
.venv\Scripts\python.exe experiments/09_kg_directional_mass/experiment.py
```

Each run writes a new timestamped directory under
`results/09_kg_directional_mass/runs/`. `--output-dir PATH` selects a new
directory; existing paths are rejected. Evidence includes strict JSON with
source hashes and environment provenance, 12 CSV tables, compressed arrays,
a self-contained report, and all seven requested figures in PNG and SVG.
See the [reviewed results index](../../results/09_kg_directional_mass/README.md).

Numerical gates are declared in `experiment.py`. Matched mass/dispersion
tolerances are 3e-14; field/energy differences 2e-12; energy relative drift
3e-14; exact control 1e-14. Fixed-continuum finest mass/field limits are
1e-5/3e-4; each family must improve coarse-to-fine by factor at least 1/0.15
or reach roundoff. Fibonacci quadrature does not guarantee monotonicity for
all grids; roundoff errors need not shrink. Minimum relative full-state pair
distance must exceed 0.1, with a higher-power separation exceeding 0.005.
Plane residuals must refine quadratically and be below 0.001 at h=0.02;
spatial/domain errors must reach 1e-11. The full gates include sensitivity,
massless, and boost checks. Failure means debug, not evidence for new physics.

## Interpretation

**PROJECT INTERPRETATION:** the directional-null momentum construction can
represent the existing mass parameter while preserving free KG predictions.
Standard KG is blind to information discarded in compressing rho into its
invariant mass. This directly continues Experiment 03's information-loss test.

No result derives KG from directional progression, proves literal internal
null momenta or physically real hidden modes, explains a mass spectrum or
Yang-Mills mass gap, or derives gravity or spin.

## Limitations

Only fixed scalar mass, free 1+1D dynamics, and the stated boundary/initial
conditions are tested. Equal-mass agreement follows analytically before
simulation. Exact-invariant runs alone do not independently validate the
solver; the residual, traveling-mode, energy, spatial, and zero-mode controls
provide that calibration. No interaction with full rho is supplied or inferred.
Scalar amplitude remains freely adjustable; no absolute physical mass scale
or physical state-selection rule is explained.

## Status

Implemented through Experiment 09 only. The results index links the measured
PASS/FAIL and all numerical values. Earlier experiment results are preserved;
Experiment 02 remains its existing scaffold. No Dirac experiment is implemented.

## Next question

Can the effective rho be physically literal? **?** Would a consistent
stress-energy / Pi_ij test require retaining its higher angular structure?
**?** Those questions remain open; this experiment requires no additional
physical degree of freedom beyond the ordinary scalar mass parameter.
