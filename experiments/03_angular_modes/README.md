## Assumption:

**INTERPRETATION:** The complete nonnegative directional momentum density
`rho(n_hat)` is worth retaining even when only its integrated quantities `A` and
`B` determine the total four-momentum. Zero net momentum need not mean absence
of underlying directional structure.

Use density per unit solid angle with separate quadrature weights. Adopt
`Q = (E/c, p_x, p_y, p_z) = (A, B)` and metric `(+---)`. Any harmonic basis must
have its normalization, real or complex convention, and coordinate conventions
documented before calculations are introduced.

## Prediction:

It should be possible to construct distinct nonnegative distributions with the
same `A` and `B`, and therefore the same mass and total momentum, but different
`l >= 2` angular content. Angular observables should distinguish these states
even though their four-momenta do not.

The proposed comparison includes a balanced pair with `B = 0` and, if useful,
a pair with the same nonzero `B`. No such pair has been calculated in this
scaffold.

## Standard result to compare against:

**ESTABLISHED:** Spherical harmonics decompose scalar angular structure into a
monopole (`l = 0`), dipole (`l = 1`), and higher modes (`l >= 2`). Orthogonality
provides the comparison framework: integrating `rho` and `rho n_hat` probes the
monopole and dipole content, while higher modes can carry information absent
from those integrated quantities.

The benchmark is angular decomposition and reconstruction, together with
`(mc)^2 = A^2 - |B|^2`. Demonstrating this information loss identifies a known
property of the representation; it does not by itself discover a new physical
degree of freedom.

Reference for the future basis convention and comparison:
[NIST DLMF, section 14.30: Spherical and Spheroidal Harmonics](https://dlmf.nist.gov/14.30).

## What result would falsify this version of the idea:

A claimed equal-four-momentum example fails if its distributions differ in `A`
or `B` beyond predeclared, converged tolerances, violate nonnegativity, or do not
actually differ in their higher modes beyond numerical uncertainty. A proposed
distinguishing observable fails if it is only a function of `A` and `B` and
cannot distinguish the controlled pair.

Before running, declare tolerances for matched moments, reconstruction errors,
and mode differences. Failure of one construction or quadrature scheme is not
a proof that the general mathematical possibility is absent; record precisely
which proposed construction or observable failed.

## Why this experiment matters

This makes the project's claim that cancellation can conceal structure
testable. It separates information already present in a scalar directional
distribution from later additions such as phase or ordered transformations.

## Method

1. Choose and document a spherical-harmonic basis, angular cutoff, sphere
   quadrature, and deterministic sampling policy.
2. Plan controlled nonnegative distributions with matching monopole and dipole
   moments and adjustable higher angular perturbations. Establish
   nonnegativity over the intended sphere, not merely at a few plotted points.
3. Integrate `A` and `B` independently of the harmonic analysis and compare the
   resulting total four-momenta and invariants.
4. Decompose each density into `l = 0`, `l = 1`, and `l >= 2` content and assess
   reconstruction errors as resolution and angular cutoff change.
5. Compare higher-mode coefficients and candidate angular observables. Separate
   orientation-dependent differences from rotation-invariant summaries, using
   rotated controls where needed.

## Measurements

- `A`, the components of `B`, invariant mass, and equal-moment residuals.
- Harmonic coefficients and angular power grouped by `l`.
- Higher-mode differences and candidate observables such as a traceless second
  angular moment, with their definitions recorded before use.
- Reconstruction error, positivity checks, cutoff, and quadrature convergence.
- Changes under rotations to identify which comparisons depend on orientation.

## Expected plots / outputs

Planned output location:

```text
results/03_angular_modes/
    summary.json
    figures/
```

The future summary should record distribution definitions, basis conventions,
sampling, tolerances, matched-moment residuals, harmonic measurements,
distinguishing observables, and outcome classification. Planned figures show
equal-`Q` distributions side by side, their angular mode spectra, and
reconstruction or moment errors versus resolution. No results are created now.

## Status

**Not implemented / not run.** `experiment.py` contains only a documented status
message; no distribution pairs or spectra have been generated.

## Notes

- **ESTABLISHED:** Higher harmonic content can be invisible to the monopole and
  dipole moments defining total four-momentum.
- **INTERPRETATION:** Retaining the complete directional distribution preserves
  structure erased by reduction to `A` and `B`.
- **SPECULATIVE:** Any dynamical or physical significance of that retained
  structure remains a separate question. This experiment assigns it neither
  phase nor spin.
- Analytic calibration cases can be specified independently of Experiments 01
  and 02. Keep any future shared utilities small and explicit.
