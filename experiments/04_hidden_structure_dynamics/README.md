# Experiment 04 — Hidden Structure Dynamics

## Assumption

**INTERPRETATION:** A directional density retains angular information beyond its
total four-momentum. That information may be operationally distinguishable if
an explicitly chosen interaction couples to it. This is a question about a
mathematical model, not a proposed internal particle structure.

Use the unchanged Experiment 03 definitions from
[`projection_lab.angular_states`](../../src/projection_lab/angular_states.py).
Both runners import the same constructors. Let
`q_z=(3*n_z^2-1)/2`, `q_xy=n_x^2-n_y^2`, and
`rho=1+d*n_x+alpha*q_z+beta*q_xy`:

| State | d | alpha | beta | Group |
| --- | ---: | ---: | ---: | --- |
| A | 0 | 0 | 0 | rest |
| B | 0 | 0.8 | 0 | rest |
| C | 0 | 0 | 0.4 | rest |
| D | 0 | 0.8 | 0.4 | rest |
| E | 0.5 | 0 | 0 | moving |
| F | 0.5 | 0.8 | 0 | moving |
| G | 0.5 | 0 | 0.4 | moving |

All are globally nonnegative; the proofs and exact minima are retained in
[Experiment 03](../03_angular_modes/README.md). Set `c=1`, metric `(+---)`:
`E=A=integral rho`, `p=B=integral rho*n`, `M^2=A^2-|B|^2`.
The state letter A and the scalar integral A are distinct uses of notation.

## Prediction

For the same probe, a rotationally invariant kernel with only `l<=1` terms
cannot distinguish members of a matched group in the continuum. Adding an
`l=2` term can detect a quadrupole difference that overlaps the probe's
quadrupole. A single probe need not resolve every pair.

Rotating the probe while holding each target fixed yields an orientation
signature. A is flat analytically; B and C have different signatures; the
contrast of D is the sum of the B and C contrasts relative to A.

## Standard result to compare against

**ESTABLISHED mathematical benchmark:** orthogonality and the spherical-harmonic
addition theorem diagonalize a rotationally invariant convolution.
For orthonormal complex harmonics, define `a_lm=integral rho*conj(Y_lm)`.
If `K(mu)=sum_l c_l P_l(mu)`, then:

```text
P_l(n dot n') = 4*pi/(2*l+1) * sum_m Y_lm(n)*conj(Y_lm(n'))
C_K Y_lm = [4*pi*c_l/(2*l+1)] Y_lm
R[rho,sigma] = sum_l [4*pi*c_l/(2*l+1)] sum_m conj(a_lm)*b_lm
```

Consequently a kernel truncated at L has zero eigenvalue for every `l>L`.
P0 couples only to the monopole, P1 only to the dipole, and P2 only to the
quadrupole. Complex coefficients describe real scalar densities; they add no
phase degree of freedom. References:
[NIST orthogonality](https://dlmf.nist.gov/14.30#E8) and
[addition theorem](https://dlmf.nist.gov/14.30#E9).

The independently integrated Cartesian implementation uses:

```text
T = integral rho(n) * (n n^T - I/3) dOmega
R = c0*A_rho*A_sigma + c1*B_rho dot B_sigma + (3/2)*lambda2*T_rho:T_sigma
```

This equals the full discrete double sum without an N-by-N allocation. It uses
measured moments and tensors, including all finite-grid errors; it does not
replace them with continuum values. Independent tests compare against literal
double sums on different target/probe grids and a Gauss–Legendre × azimuth grid
that exactly integrates the test polynomials, including modes 3–5 that these
kernels cannot see. Joint rotation invariance is tested too.

## What result would falsify this version of the idea

A failure of matched four-momenta, a persistent low-order contrast, a vanishing
predicted quadrupole signal, or disagreement with the harmonic calculation
would fail this implementation. Debug integration before assigning a physical
meaning to a discrepancy. A probe orthogonal to a state difference is an
expected null result, not evidence that all quadrupoles are undetectable.

Thresholds were fixed before the run:

| Diagnostic | Acceptance |
| --- | --- |
| Experiment 03 precondition | All original checks, at these sample counts and l_max=4 |
| Finest low-order within-group contrast / `(4*pi)^2` | <=1e-5 |
| Every finest fixed/swept response error / `(4*pi)^2` | <=1e-5 |
| Tensor/harmonic response disagreement / `(4*pi)^2` | <=1e-12 at all N |
| Finest probe coefficient error / `sqrt(4*pi)` | <=5e-5 |
| Absolute A/B-vector/abs(B)/M/Q and low-response residual reduction | >=10-fold, coarsest to finest |
| A/B z quadrupole contrast / `(4*pi)^2` | >=0.005 |
| Relative error of A/B z contrast against analytic value | <=1e-3 |
| Coarsest-to-finest A/B z signal change / analytic signal | <=1e-3 |
| Nonnegativity | Proven probe lower bounds and unmodified state bounds |

The precondition also checks all nine within-group pair distances against their
analytic finite values. A poor-resolution run must fail; no moments are fitted,
clipped, renormalized, or overwritten. Tests verify this failure behavior.

## Why this experiment matters

Experiment 03 established that `rho -> Q` is many-to-one. This experiment asks
whether that discarded information has an operational consequence under a
specified coupling. It explains both detection and invisibility by mode overlap.

## Method

Define `mu=n dot n'`, `P2(mu)=(3*mu^2-1)/2`, and the raw double-integral response
`R=integral integral rho(n)*sigma(n')*K(mu) dOmega dOmega'`.
No response normalization is inserted into this definition.

The exact fixed kernels are:

```text
K_low(mu)  = 1 + 0.25*mu
K_quad(mu) = 1 + 0.25*mu + 0.5*P2(mu)
```

Both kernels are nonnegative on [-1,1]; their minima are 0.75 and 35/48.
The primary probes are:

```text
sigma_a(n) = 1 + 0.6*P2(n dot a)
sigma_z(n) = 1 + 0.6*q_z(n)
sigma_x(n) = 1 + 0.6*(3*n_x^2-1)/2
```

Each primary probe has global minimum 0.7, monopole `4*pi`, zero dipole, and
known quadrupole orientation. Use exactly the same probe for every target.
The supplementary fixed probe `1+0.3*n_x+0.6*q_z` has lower bound 0.4
and dipole `(0.4*pi,0,0)`. It exercises the c1 term with nonzero input;
the primary even probes cannot do this in the continuum.

1. Audit the Experiment 03 precondition at `N=500,2000,10000` using its existing
   runner and shared constructors. Preserve the signed invariant and all residuals.
2. Evaluate fixed z, x, and supplementary probes at each N using unmodified
   midpoint-z Fibonacci samples and weights `4*pi/N`. No randomness is used.
3. Evaluate each response independently from Cartesian tensors and measured
   harmonic coefficients. Retain errors against closed-form continuum responses.
4. At N=10000 sweep 73 equally spaced angles, 0–180 degrees inclusive, on
   each meridian: `a_xz=(sin(theta),0,cos(theta))` and
   `a_yz=(0,sin(theta),cos(theta))`. The target never rotates or evolves.
5. Save all responses, measurements, checks, provenance, and figures in a fresh run.

For a probe `sigma=1+h*n_x+0.6*P2(n dot a)`, the closed-form prediction is:

```text
R_low = (4*pi)^2 * [1 + 0.25*d*h/9]
R_quad - R_low = (4*pi)^2 * (0.5*0.6/25)
                * [alpha*P2(a_z) + beta*(a_x^2-a_y^2)]
```

Thus the xz signature is proportional to
`alpha*P2(cos(theta))+beta*sin(theta)^2`; the yz signature reverses the beta
term. A z probe has no q_xy overlap: it cannot distinguish A/C, B/D, or E/G.
The combination of orientations distinguishes every compared pair.

**Optional Part 4 omitted.** A response functional alone supplies no justified
conservative evolution generator. Parts 1–3 answer the operational question;
no full-state time trajectories or dynamical conservation claims are made.

## Measurements

Target and probe records include A, all B components, M, signed M², full-density
L2 norm, tensors, measured complex harmonic coefficients through `l=4`, and
angular powers `P_l=sum_m |a_lm|^2`. Target coefficients, powers, and pair
distances retain the independent Experiment 03 references. Probe coefficients
retain rotated analytic references. Harmonic powers above l=2 are quadrature
leakage for these polynomials.

Every response is linked to those records by `(sample_count,label)` and
`(sample_count,probe)`, so unchanged moment/mode data are stored once. Fixed and
swept records contain raw low/quad responses, continuum predictions, errors,
and independently measured harmonic responses. Sweeps also record plane and
angle in radians and degrees. Pair records retain component, vector-norm,
momentum-magnitude, mass, and Euclidean Q residuals. The Euclidean Q norm is
a numerical diagnostic, not a Lorentz invariant.

## Results

The default run passes all 15 Experiment 04 checks and all 12 precondition checks.
The [final recorded report](../../results/04_hidden_structure_dynamics/runs/20260908T191742_079597Z/report.md)
contains the measured tables, all checks, and links to the ten CSV files.
The [strict JSON summary](../../results/04_hidden_structure_dynamics/runs/20260908T191742_079597Z/summary.json)
records provenance and every measurement. The initial passing run is retained too.

Figures (each also available as SVG alongside the PNG):

- [Low-order control](../../results/04_hidden_structure_dynamics/runs/20260908T191742_079597Z/figures/01_low_order_control.png)
- [Quadrupole probe](../../results/04_hidden_structure_dynamics/runs/20260908T191742_079597Z/figures/02_quadrupole_probe.png)
- [Orientation signatures](../../results/04_hidden_structure_dynamics/runs/20260908T191742_079597Z/figures/03_orientation_signatures.png)
- [Convergence](../../results/04_hidden_structure_dynamics/runs/20260908T191742_079597Z/figures/04_convergence.png)

| Group | Exact A=E | Exact B=p | Exact M |
| --- | --- | --- | --- |
| A–D | 4*pi | (0,0,0) | 4*pi |
| E–G | 4*pi | (2*pi/3,0,0) | (2*pi/3)*sqrt(35) |

The full measured values are in the run report. At N=10000 the maximum
within-group delta A is 6.55669e-8, norm(delta B) is 9.33674e-6, and delta M is
1.08004e-6. Full-state pair distances remain 0.732233–1.464466.

| N | max delta R_low (fixed probes) | A/B z delta R_quad |
| ---: | ---: | ---: |
| 500 | 9.40846e-4 | 1.5156346 |
| 2000 | 6.27661e-5 | 1.5159501 |
| 10000 | 1.44192e-6 | 1.5159704 |

The continuum A/B z contrast is 1.515971236. The low-order residual improves
about 652-fold; the pair-Q residual improves about 37-fold. Every finest
fixed/swept response agrees with its analytic prediction within the declared
tolerance, and the tensor and harmonic evaluations agree near roundoff.

## Interpretation

1. **Do the states still share E,p,M?** Yes within each group exactly in the
   continuum, with measured errors shrinking under refinement.
2. **Can l<=1 interactions distinguish them?** No beyond integration error,
   because those kernels depend only on A and B for any fixed probe.
3. **Can an l=2 interaction distinguish them?** Yes when its probe overlaps the
   quadrupole difference; the fixed z probe leaves specific expected degeneracies.
4. **Does the signal remain finite?** Yes; A/B z converges to 1.515971236 while
   moment and low-order-response residuals approach zero.
5. **Can harmonic coupling predict it?** Yes: eigenvalues and m-resolved overlaps
   give the measured response curves, including zeros and sign changes.
6. **What minimum extra structure is required?** A nonzero kernel coefficient
   at the differing mode (here l=2) plus a nonzero overlap of that difference
   with the probe's same-mode content. An isotropic probe cannot supply it.

Information invisible to total four-momentum can become **operationally
distinguishable under this minimal angular coupling**. This does not identify
spin, particle substructure, hidden variables, missing physical information in
relativity, or a fundamental quadrupole interaction. Actual time evolution and
physical realization remain additional questions.

## Status

**Implemented and run: PASS (Parts 1–3).** The test suite passes 166 tests,
including Experiment 01/03 regressions and independent angular-kernel checks.
All later experiment and results scaffolds were preserved and renumbered to
05 Phase Winding, 06 Clifford Holonomy, and 07 Spinor Emergence. None is implemented
here. Existing recorded results, including the user's untracked Experiment 03
run, remain untouched.

## Notes

Run from the repository root:

```powershell
.\.venv\Scripts\python.exe experiments\04_hidden_structure_dynamics\experiment.py
.\.venv\Scripts\python.exe -m pytest
```

Options: `--samples` (at least two distinct counts >=2), `--angle-count`
(>=5, default 73), `--output-dir` (absent or empty destination). Default results
go to `results/04_hidden_structure_dynamics/runs/<UTC run ID>/`.
Exit codes: 0 PASS, 1 unresolved numerical discrepancy, 2 invalid CLI input.

Artifacts: `summary.json`, `report.md`, `states.csv`, `pairs.csv`,
`angular_power.csv`, `coefficients.csv`, `responses.csv`,
`orientation_sweep.csv`, `convergence.csv`, `probes.csv`,
`probe_coefficients.csv`, `probe_power.csv`, and four PNG/SVG figures.
The summary retains runtime versions, command, Git revision/dirty state,
source SHA-256 hashes, fixed constants/tolerances, sampling, checks, and paths.
JSON forbids nonfinite values. No existing output files are overwritten.

Expected numerical behavior: even an isotropic target has a tiny finite-grid
orientation ripple; rest/moving counterpart responses differ slightly because
the unsymmetrized grid retains dipole integration error. The supplementary
dipole probe also produces a real cross-group shift of `(4*pi)^2/240`.
Neither effect changes the within-group conclusion. Fibonacci grids are not
nested, so arbitrary intermediate resolutions need not improve monotonically.

This task stops after Experiment 04.
