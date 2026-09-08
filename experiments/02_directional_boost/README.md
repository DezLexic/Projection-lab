## Assumption:

**INTERPRETATION:** An isotropic directional momentum distribution represents a
rest state with positive invariant mass. Its complete directional distribution,
including the angular weights, is the object to transform under a Lorentz boost.

Use `Q = (E/c, p_x, p_y, p_z)` with signature `(+---)`. Choose an **active** boost
of velocity `+v`, so a rest state acquires momentum in the `+v` direction. Treat
`rho` as density per solid angle and keep quadrature weights separate; discrete
point contributions instead carry integrated momentum weights.

## Prediction:

When the directional representation is transformed consistently, integrating
the transformed distribution should reproduce

```text
E' = gamma m c^2
p' = gamma m v
gamma = 1 / sqrt(1 - |v|^2 / c^2)
```

for an initially isotropic rest state. The sphere's angular distribution and
weights should change while the total invariant mass remains the same. The
experiment will also ask whether distributions with identical total
four-momentum remain distinguishable through their complete transformed angular
structure. These statements are planned targets, not reported findings.

## Standard result to compare against:

**ESTABLISHED:** Lorentz transformations act on null four-momenta and their sum;
boosts change null-ray directions and momentum magnitudes while preserving the
Minkowski norm of the total four-momentum. Aberration and the corresponding
solid-angle change provide the distribution-level benchmarks.

The law transforming `rho(n_hat) dOmega` must be derived and documented for this
specific momentum-density convention before implementation. Do not substitute a
formula for a differently defined quantity such as number density or radiative
intensity without checking its meaning. A direct boost of the final `Q` is only
an independent comparison calculation.

## What result would falsify this version of the idea:

A proposed transformation rule for the full distribution fails if its integrated
energy or momentum disagrees with the active-boost benchmark beyond declared
and converged numerical error, or if it changes invariant mass beyond that
error. Failure to recover the original distribution after an inverse boost,
apart from controlled sampling or interpolation error, also rejects that rule.

Agreement obtained only by transforming the final `Q` does not test this
experiment's prediction. Record tolerances, sampling refinement, and any
regridding method before running; distinguish a bad proposed transformation law
from a numerical implementation error.

## Why this experiment matters

Experiment 01 calibrates the total four-momentum. This experiment asks whether
the underlying representation has a coherent transformation law and whether its
retained angular information can be followed between boosted states.

## Method

1. Use an analytically specified isotropic rest distribution and a range of
   subluminal velocities, including zero and opposite boost directions.
2. Derive the transformations of each null contribution, its direction, and its
   weight. Separately account for the solid-angle measure when describing the
   transformed object as a density.
3. Transform the complete distribution and integrate it to obtain `A'`, `B'`,
   and its invariant. Compare with the independently boosted total `Q`.
4. Check inverse-boost recovery and convergence. Keep transformation error
   separate from any interpolation or sphere-resampling error.
5. Plan controlled non-isotropic pairs with the same `A` and `B` to inspect how
   information beyond total four-momentum transforms. These controls must not
   make this experiment depend on an implemented Experiment 03.

## Measurements

- Integrated `E'`, each component of `p'`, and invariant mass.
- Errors against the active-boost formulas and independently transformed `Q`.
- Direction and integrated weight changes of sampled null contributions.
- Distribution-level inverse-boost error and its convergence with resolution.
- Angular summaries or density differences that distinguish equal-`Q` controls.

## Expected plots / outputs

Planned output location:

```text
results/02_directional_boost/
    summary.json
    figures/
```

The future summary should include density and boost conventions, velocity,
sampling, tolerances, transformed integrated quantities, benchmark errors, and
outcome classification. Planned figures compare rest and boosted distributions,
energy and momentum versus speed, and inverse-boost errors versus resolution.
No output artifacts are produced now.

## Status

**Not implemented / not run.** The transformation law is to be derived later;
`experiment.py` only reports that it is a scaffold.

## Notes

- **ESTABLISHED:** Lorentz kinematics supplies the calibration results.
- **INTERPRETATION:** A boost deforms the retained directional representation of
  the state.
- **SPECULATIVE:** Extra angular information may have a physical role beyond
  encoding a distribution. Mere retention of that information does not establish
  such a role.
- Record exact equivalence to an existing representation as a useful outcome.
  Do not infer spin or gravity from successful boost covariance.
