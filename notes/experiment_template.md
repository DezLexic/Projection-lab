## Assumption:

State one concrete construction to test. Label each premise **ESTABLISHED**,
**INTERPRETATION**, or **SPECULATIVE**. Declare the state variables, units,
normalization, and transformation conventions needed by this version.

## Prediction:

State a measurable prediction before implementation. Identify the inputs and
parameter range over which it is expected to hold. Separate analytic expectations
from numerical claims that have not yet been tested.

## Standard result to compare against:

Name the mathematical or physical benchmark and record its equation or reference.
Specify conventions and comparison tolerances. If no direct benchmark exists,
identify the nearest consistency test and the remaining gap.

## What result would falsify this version of the idea:

Give a specific counterexample or failure criterion, including the tolerance and
resolution checks needed to distinguish it from numerical error. State which
claim would fail and which broader questions would remain open.

## Why this experiment matters

Explain the single question it resolves and the independent value of a negative
or equivalence result. Avoid relying on success in later experiments.

## Method

1. Declare inputs, parameter choices, and any random seed.
2. Describe the smallest construction and comparison that test the prediction.
3. Identify resolution, convergence, and convention checks relevant to the test.
4. Record additional assumptions introduced during implementation.

## Measurements

List observables, units, error measures, and predeclared acceptance criteria.
Distinguish properties of the full state from properties of its reduced moments.

## Expected plots / outputs

Plan outputs under `results/<experiment_id>/`:

- `summary.json`: experiment identifier, execution status, parameters, units,
  conventions, seed if applicable, method/resolution, measurements, benchmark
  errors, tolerances, code revision, and conclusions.
- `figures/`: plots that directly support the comparison, with labeled axes and
  units.

Create these artifacts only after a real run. Keep pending values absent or
explicitly unavailable; never substitute example values for measurements.

## Status

**Scaffold only; not implemented or run.** No numerical result or conclusion has
been established in this repository.

After running, record the outcome supported by evidence:

- Reproduces established physics.
- Is mathematically equivalent to known physics.
- Fails.
- Requires extra assumptions.
- Produces an unresolved structure.

If several claims receive different outcomes, report them separately.

## Notes

Record references, limitations, unresolved definitions, and follow-up questions.
Keep the model version and provenance of any imported mathematical structure
explicit. Distinguish a known analytic identity from a completed numerical check.
