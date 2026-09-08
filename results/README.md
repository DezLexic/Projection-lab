# Results discipline

There are no experimental results yet. Empty experiment output directories are
reserved using `.gitkeep`; these files are not evidence that an experiment ran.
Create summaries and figures only from actual calculations.

The planned layout for each experiment is:

```text
results/01_null_sphere_mass/
    summary.json       # created by a future implemented run
    figures/           # generated plots from the same run
```

If multiple runs must be retained, use an explicit run subdirectory and record
its identifier. Avoid silently overwriting the evidence behind an interpretation.
Research outputs are not globally ignored by Git; retain relevant reviewed
summaries and plots while keeping temporary artifacts local.

## Planned machine-readable record

Define the exact JSON schema with Experiment 01. It should contain:

- Experiment ID, run ID/time, command, source revision and dirty-state indicator,
  Python version, and relevant dependency versions.
- Assumption under test, state representation, units, metric and boost
  conventions, all parameters, sampling/quadrature rule, resolution, and seed
  where randomness is used.
- Measured quantities, analytic or independent benchmark values, absolute errors,
  relative errors where defined, and explicit absolute/relative tolerances.
- Convergence evidence, invariant checks, numerical limitations, and paths to
  figures or retained raw data.
- Outcome and a short explanation tied to the stated falsification criterion.

Use valid JSON: no NaN or Infinity tokens. Represent undefined quantities
explicitly, for example as `null` with an explanation. Zero-valued benchmarks
need an absolute error rule. Distinguish unavailable data from measured zero.

## Interpreting a run

Separate **ESTABLISHED** benchmarks, **INTERPRETATION** of those benchmarks,
and **SPECULATIVE** assumptions. Record the applicable outcome:

- Reproduces established physics.
- Is mathematically equivalent to known physics.
- Fails the tested version's criterion.
- Requires extra assumptions.
- Produces an unresolved structure.

A discrepancy caused by quadrature, tolerances, or an implementation defect
must be investigated before being called a physical falsification. Conversely,
numerical agreement alone does not prove an identity. Preserve negative and
inconclusive results with the same provenance as successful comparisons.

## Planned figures

Label axes, units, state parameters, and comparison curves. Link each figure to
its summary and show error or resolution dependence where relevant. Visualization
is evidence only when the underlying measured quantities and method are recorded.
