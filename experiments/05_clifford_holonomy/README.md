## Assumption:

**SPECULATIVE:** Ordered directional transformations may retain information that
is absent from a scalar balance of directional changes. The proposed starting
generators are time-space bivectors:

```text
Kx = t ^ x,  Ky = t ^ y,  Kz = t ^ z
Ux = exp(a Kx),  Uy = exp(b Ky),  Uz = exp(c Kz)
H = Ux Uy Ux^-1 Uy^-1.
```

Use Minkowski metric signature `(+---)` and active boosts, consistent with the
shared utilities. The generator normalization, relation of `a`, `b`, and `c` to
rapidity, representation, and left-to-right versus right-to-left action must be
fixed before implementation.
The displayed expressions are a conceptual starting point, not a completed
computational convention.

## Prediction:

Noncommuting directional transformations may produce a nonidentity ordered
product even when their signed scalar parameters cancel. The actual product may
have a rotational component that can be compared with established Lorentz
composition results.

Questions to investigate:

- What rotational component appears in the chosen ordered transformation?
- Does it reproduce the corresponding known Wigner/Thomas rotation?
- Can scalar directional differences sum to zero while the ordered
  transformation remains nontrivial?
- What information belongs to the path and order rather than a net displacement
  or scalar total?

## Standard result to compare against:

**ESTABLISHED:** Lorentz/Clifford algebra and Wigner/Thomas rotation are the
benchmarks. Compare a Clifford representation with an independently constructed
Lorentz matrix representation of the same transformations and conventions.

Compare the rotational component extracted from the actual loop product with
the established Wigner/Thomas result for the same sequence, frame choice, and
decomposition. The finite boost commutator `H` must not be assumed to be a pure
rotation. A small-parameter comparison and a finite-parameter comparison are
separate checks; document which is being used.

If the result reproduces Wigner rotation, record a successful identification of
known structure rather than a new discovery.

## What result would falsify this version of the idea:

A claimed implementation of Lorentz/Clifford transformations fails calibration
if it violates the declared metric-preservation or inverse checks, or disagrees
with its independently computed matrix benchmark beyond predeclared tolerances.
Resolve such failures before interpreting the candidate construction.

For a declared noncommuting example, the claim of retained order information
fails if the purported nontrivial product is a representation, convention, or
numerical artifact. A stronger claim of extra structure beyond known Lorentz
composition is unsupported if the complete result is accounted for by the
benchmark. If the proposed scalar-balance condition does not hold in the tested
construction, the example does not establish the balance claim.

## Why this experiment matters

Earlier experiments retain directional and phase information. This experiment
adds the possibility that the order of transformations carries information.
**INTERPRETATION:** A balanced list of directional changes can be a different
description from an ordered transformation history. Their relationship should
be made precise and compared with known geometry.

## Method

1. Fix the `(+---)` basis convention, bivector normalization, parameter-to-rapidity
   relation, representation, transformation action, and product order in a
   written convention record.
2. Define the quantity called a scalar directional difference and the balance
   condition being tested. State whether “loop” means an ordered group word, a
   closed path in a specified space, or both. Scalar parameter cancellation does
   not by itself certify geometric closure.
3. Implement the same elementary boosts in a minimal Clifford representation
   and an independent Lorentz matrix representation. Check each elementary
   transformation and inverse before composing them.
4. Compare `Ux Uy` with `Uy Ux`; include identity, zero-parameter, and collinear
   controls alongside noncollinear examples.
5. Form the actual `H` and state a precise decomposition and reference frame for
   separating its boost and rotation components. Measure any residual boost;
   do not discard it to force a rotational answer.
6. Compare the extracted rotational component with the matching Wigner/Thomas
   benchmark. Study both small parameters and finite parameters without
   substituting a small-parameter approximation for the full product.
7. Compare reordered and reversed sequences using the same conventions, and
   classify the information retained by the full transformation.

## Measurements

- Signed scalar parameter totals and the separately defined closure diagnostics.
- Matrix/Clifford agreement on a shared basis or set of reference four-vectors.
- Metric-preservation and inverse residuals.
- Difference between ordered products, and deviation of `H` from identity.
- Boost component and rotational component under the declared decomposition,
  including rotation angle and axis when those quantities are well defined.
- Residuals against the matching Wigner/Thomas prediction.
- Sensitivity to transformation scale, numerical precision, and action order.

Set parameter ranges, error tolerances, decomposition conventions, and expected
control behavior before a future run. Record ill-defined or degenerate axis
cases explicitly rather than assigning an arbitrary physical interpretation.

## Expected plots / outputs

Planned outputs, to be created only by a future implemented run:

- `results/05_clifford_holonomy/summary.json`: metric and action conventions,
  generator normalization, sequence and parameters, scalar balance/closure
  checks, boost and rotation diagnostics, benchmark errors, and classification.
- `results/05_clifford_holonomy/figures/`: order-comparison plots, rotational and
  residual-boost components versus parameters, and benchmark-error plots.

Classify a run as reproducing established physics, mathematically equivalent to
known physics, failing the tested claim, requiring extra assumptions, or producing
an unresolved structure. No numerical artifacts are created by this scaffold.

## Status

Not implemented / not run.

The Python file is a documentation stub. It performs no calculations and writes
no results.

## Notes

- Benchmark reading: [Rotations associated with Lorentz boosts](https://arxiv.org/abs/math-ph/0401032).
  Use it to help select the matching composition case and conventions before
  implementing the Wigner-rotation comparison.
- The algebraic commutator sequence is not automatically a closed spacetime
  trajectory or a transformation that restores every initial four-vector.
- A rotor representation is an explicit mathematical ingredient. Record its
  introduction and the equivalences used when interpreting it, so Experiment 06
  can distinguish an inserted lift from any later emergence claim.
- An established noncommutativity result is useful calibration even if no
  additional project-specific structure remains.
