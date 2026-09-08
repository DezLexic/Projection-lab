## Assumption:

**INTERPRETATION:** Retain a nonnegative directional momentum density
`rho(n_hat)` over the unit sphere, including opposing contributions whose net
spatial momentum cancels. A balanced directional state is the project's proposed
picture of rest.

Use `Q = (E/c, p_x, p_y, p_z)` and Minkowski signature `(+---)`. The density
`rho` is per unit solid angle; spherical quadrature weights are separate. For a
discrete directional point contribution, use its integrated momentum weight
`p_i` and write `q_i = p_i (1, n_hat_i)` rather than treating `p_i` as a sampled
density.

## Prediction:

The planned calibration should reproduce these analytic benchmarks:

- An isotropic distribution with positive total weight has zero net spatial
  momentum and a positive mass-squared invariant.
- At fixed positive total weight, concentrating all directions onto one ray
  approaches zero invariant mass.
- Two opposing point contributions along `+x` and `-x`, with nonnegative
  integrated momentum weights `p_plus` and `p_minus`, satisfy
  `(mc)^2 = 4 p_plus p_minus`.
- Sphere integration should approach the analytic values as the sampling is
  refined.

These are expected comparison results, not results obtained in this repository.

## Standard result to compare against:

**ESTABLISHED:** The invariant mass of a collection of future-directed null
four-momenta is determined by its total four-momentum. The proposed density
representation uses

```text
A = integral rho(n_hat) dOmega
B = integral rho(n_hat) n_hat dOmega
Q = (A, B)
(mc)^2 = A^2 - |B|^2

(mc)^2 = double_integral rho(n_hat) rho(n_hat_prime)
         * [1 - n_hat dot n_hat_prime] dOmega dOmega_prime
```

This invariant-mass relation is standard relativistic physics. Matching it is
calibration of the representation and eventual implementation, not evidence for
additional physical claims about temporal progression.

## What result would falsify this version of the idea:

The proposed numerical representation fails calibration if, after controlling
normalization, conventions, and quadrature error, it persistently fails any of
the analytic benchmark cases or disagrees between the single-integral and
pairwise formulas. A negative invariant beyond the declared numerical tolerance
for nonnegative weights also fails the calibration.

Before running, record absolute and relative tolerances, the resolution sweep,
and how near-zero comparisons are handled. A bug or under-resolved grid is a
failed implementation, not by itself a falsification of the broader intuition.
Do not move to later claims until the calibration discrepancy is understood.

## Why this experiment matters

This is the independent starting point for the project. It checks that retaining
opposing directional contributions reproduces the known mass invariant before
asking what additional information a complete distribution might contain.

## Method

1. Specify units, total-weight normalization, sphere samples, and integration
   weights. Check that the quadrature weights approximate the sphere's area.
2. Prepare an isotropic density, a family of increasingly concentrated
   directional densities, and exact opposing point contributions.
3. Compute the planned `A`, `B`, and invariant using explicit sums or integrals.
   Keep the point-contribution case separate from sampled-density quadrature.
4. Compare the two invariant expressions and the analytic cases across a
   deterministic resolution sweep. If sampling uses randomness, record its seed.
5. Record whether the eventual implementation reproduces the established
   result, fails calibration, or remains unresolved because of numerical error.

## Measurements

- `A`, the three components and magnitude of `B`, and `A^2 - |B|^2`.
- Mass derived from the invariant only once numerical validity is checked.
- Absolute and relative errors against each analytic benchmark, with absolute
  errors used for zero targets.
- Agreement of the direct and pairwise invariant formulas.
- Sphere-weight normalization, resolution, concentration parameter, and any
  deterministic seed.

## Expected plots / outputs

Planned output location:

```text
results/01_null_sphere_mass/
    summary.json
    figures/
```

The future summary should record inputs, conventions, numerical tolerances,
measurements, benchmark errors, and the outcome classification. Planned figures
include directional-density views, convergence errors versus resolution, and
invariant versus directional concentration. No results or plots are created by
the scaffold.

## Status

**Not implemented / not run.** `experiment.py` is a documented placeholder and
does not calculate quantities or write results.

## Notes

- **ESTABLISHED:** The null-momentum mass invariant is the calibration target.
- **INTERPRETATION:** Balanced directional momentum offers a visualization of a
  state with nonzero mass and zero net momentum.
- **SPECULATIVE:** Connecting that visualization to fundamental local temporal
  progression is outside this calibration.
- Keep this experiment independently runnable when implemented. No phase,
  holonomy, spinor, gravity, or neural-network machinery belongs in its first
  implementation.
