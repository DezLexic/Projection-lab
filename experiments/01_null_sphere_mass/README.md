## Assumption:

**INTERPRETATION:** Retain nonnegative directional momentum contributions, including
opposing contributions with zero net spatial momentum. A balanced state may be
visualized as directional activity at rest.

Use natural units c=1, four-momentum Q=(A,B)=(E,p), and metric (+---).
For sphere densities, rho_i is per solid angle and w_i=4*pi/N is geometric;
the integrated contribution is p_i=rho_i*w_i. Point beams carry integrated
weights directly and receive no additional solid-angle factor.

## Prediction:

Four cases are implemented with independent analytic comparisons:

| Case | State | Analytic A | Analytic B | Analytic M |
| --- | --- | --- | --- | --- |
| Isotropic | rho=1 | 4*pi | (0,0,0) | 4*pi |
| Aligned | One +x point beam with integrated weight 4*pi | 4*pi | (4*pi,0,0) | 0 |
| Opposing | p_plus=1, p_minus from 1 to 0 | 1+p_minus | (1-p_minus,0,0) | 2*sqrt(p_minus) |
| Smooth bias | rho=1+a*n_x | 4*pi | (4*pi*a/3,0,0) | 4*pi*sqrt(1-a^2/9) |

An isotropic continuum has zero net momentum and positive invariant mass.
The aligned point measure checks the exact opposite limit. The smooth dipole
family remains broad: even as abs(a) approaches 1, abs(B)/A approaches only 1/3.
It does not approach the aligned limit. For opposing beams, the balanced endpoint
maximizes mass over the specified p_minus interval [0,1] with p_plus=1.

## Standard result to compare against:

**ESTABLISHED:** Ordinary relativistic addition of future-directed null momenta:

```text
q_i = p_i (1, n_hat_i)
A = sum_i p_i
B = sum_i p_i n_hat_i
M^2 = A^2 - |B|^2
    = sum_i,j p_i p_j (1 - n_hat_i dot n_hat_j)
```

The continuum benchmarks use integral(n_hat)=0 and
integral(n_i*n_j)=(4*pi/3)*delta_ij. Opposing beams give M^2=4*p_plus*p_minus.
These are calibration targets, not new physical claims.
See [PDG's Kinematics review](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf),
sections 49.1–49.2, for the standard invariant and system four-momentum.

## What result would falsify this version of the idea:

The numerical construction fails calibration if it persistently disagrees with
the stated analytic cases after controlling numerical error. Negative M^2 beyond
a floating-point allowance or disagreement between the direct and pairwise
formulas is also a calibration discrepancy.

The following targets were declared before the recorded run:

- At the finest sphere resolution, every A, vector B, abs(B), and M error divided
  by analytic A must be at most 1e-5. M^2 error is divided by analytic A^2.
- Point-beam and direct-versus-pairwise comparisons use atol=rtol=1e-12.
- The finest isotropic abs(B)/(4*pi) must be at most 1e-5 and at least ten times
  smaller than at the coarsest resolution.
- Coarse rows may exceed the finest-grid target. Their errors are retained;
  they do not individually determine the run's outcome.

A failed numerical comparison is reported as an unresolved calibration
discrepancy, not automatically as a physical falsification. No thresholds are
adjusted after seeing a run.

## Why this experiment matters

It verifies that a collection of individually null components can have a timelike
total four-momentum, including a balanced state with positive mass. This supplies
a checked numerical foundation for studying retained directional information
later. The experiment stands independently of phase, spin, Clifford structure,
and temporal progression fields.

## Method

1. Generate a deterministic midpoint-z Fibonacci sphere:
   z_i=1-2*(i+1/2)/N and phi_i=i*pi*(3-sqrt(5)), with x and y on the unit sphere.
   Use equal weights 4*pi/N. Points are not artificially paired or balanced.
2. Evaluate the identical continuum states on N=100,500,2000,10000.
   The default anisotropy sweep has 41 values from -0.95 to +0.95, with literal
   a=0 at the midpoint. Each resolution uses the same density formula.
3. Sum the weighted null contributions explicitly. Compute the signed invariant
   from the resulting four-vector and compare with the independent formulas.
4. Evaluate the exact aligned beam and 51 opposing-beam values from p_minus=1
   to 0. Point weights are summed directly.
5. Independently check the pairwise formula on isotropic and maximum-bias grids
   with N=min(256,coarsest N), plus aligned and opposing controls. This O(N^2)
   check uses bounded blocks; the full sphere sweeps use O(N) sums.
6. Record all measurements and convergence residuals before making plots.

The Fibonacci grids are not nested. Quadrature errors need not decrease at every
possible N; the test checks overall improvement rather than imposing monotonic
behavior. No random seed is needed for the runner; randomized unit tests use
explicit seeds.

## Measurements

Each state records A, all three components of B, abs(B), signed M^2, M, analytic
values, absolute errors, relative errors, normalized errors, and comparison
status. Vector error means the Euclidean norm of B-B_analytic.

Relative error is undefined at an exactly zero analytic reference: it is JSON
null and a blank CSV cell. Absolute errors remain available. The convergence
plot uses errors normalized by 4*pi, including isotropic abs(B)/(4*pi).

Signed M^2 is never clipped. Only its square root may use zero for a tiny negative
value within 64*float64_epsilon*max(A^2,abs(B)^2); that decision is recorded.
A more negative invariant gives M=null and a failed comparison. Both direct and
pairwise formulas have floating-point cancellation limits near null states.

## Expected plots / outputs

From the repository root, with Python 3.12+ and dependencies installed:

```powershell
.\.venv\Scripts\python.exe experiments\01_null_sphere_mass\experiment.py
.\.venv\Scripts\python.exe -m pytest
```

For a fresh checkout, first run python -m venv .venv and then
.venv\Scripts\python.exe -m pip install -e ".[dev]".
See the [root setup instructions](../../README.md) for other systems.

The default output directory is results/01_null_sphere_mass/runs/<UTC run ID>/:

- summary.json: all cases, analytic errors, convergence, checks, conventions,
  parameters, command, dependency versions, Git revision/dirty status, source
  hashes, and the outcome.
- measurements.csv: the same measured states in a flat table.
- figures/mass_vs_anisotropy and figures/momentum_vs_anisotropy: PNG and SVG.
- figures/error_vs_samples: PNG and SVG.
- figures/opposing_beam_mass: PNG and SVG.
- figures/directional_sphere.png: three 3D views with radius and color encoding
  rho, consistent scales, and a unit-sphere reference. Up to 1,200 deterministically
  selected directions from the actual finest grid are displayed; all N directions
  contribute to the numerical integrals.

Use --help to see --samples, --anisotropy-max, --anisotropy-points, --beam-points,
and --output-dir. Each default run gets a new directory. Existing run artifacts
in an explicit destination are protected from overwriting. Exit codes are 0
for passing calibration, 1 for unresolved comparisons, and 2 for invalid CLI input.

## Status

**Implemented and run: reproduces established physics within the declared targets.**

The [recorded calibration](../../results/01_null_sphere_mass/runs/20260908T064539_900881Z/summary.json)
contains 220 measured states and all five figures. Its isotropic results are:

| N | abs(B) | abs(B)/(4*pi) |
| --- | --- | --- |
| 100 | 3.04201e-3 | 2.42075e-4 |
| 500 | 4.22832e-4 | 3.36479e-5 |
| 2,000 | 7.14584e-5 | 5.68648e-6 |
| 10,000 | 1.16664e-5 | 9.28383e-7 |

The residual improves by about 261 times. At N=10,000, isotropic
M=12.566370614353753, against 4*pi=12.566370614359172.
The aligned mass is exactly zero in this run. The opposing sweep's maximum
absolute mass error is 2.22e-16. Across the finest-grid dipole sweep, the maximum
relative mass error is 4.21e-7. All five aggregate calibration checks pass.

## Notes

- **ESTABLISHED:** The run numerically reproduces the standard null-momentum
  invariant, including positive mass for a balanced collection.
- **INTERPRETATION:** Balanced directional content is a useful visualization of
  a massive rest state.
- **SPECULATIVE:** A physical mechanism based on local temporal progression
  remains untested here.
- Isotropic mass error alone is a weak quadrature test because it is quadratic
  in the momentum residual; the explicit vector convergence check is essential.
- Source hashes identify the implementation used even though the retained run
  was generated from an uncommitted checkout. At that run, later experiments
  remained stubs. The current sequence implements 03 and 04; 02 and 05–07
  remain scaffolds.
