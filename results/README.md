# Results discipline

Experiment 03's [angular-information report](03_angular_modes/runs/20260908T160634_655628Z/report.md)
records a passing comparison of seven nonnegative distributions, with all
state/pair measurements, harmonic coefficients, and powers in the same run folder.
Its initial successful run is retained as well. Experiment 01's artifacts are unchanged.

Experiment 01's [recorded calibration](01_null_sphere_mass/runs/20260908T064539_900881Z/summary.json)
passes its declared analytic and convergence checks. Empty experiment output directories reserved using `.gitkeep` are not
evidence that an experiment ran. Create summaries and figures only from actual
calculations.

The default Experiment 01 layout is:

```text
results/01_null_sphere_mass/runs/<UTC run ID>/
    summary.json       # provenance, measurements, comparisons, and outcome
    measurements.csv   # tabular measurements from the same run
    figures/           # generated plots from the same run
```

Each default run receives a new directory and records its identifier. An explicit
`--output-dir PATH` is also supported; existing run artifacts are rejected.
Avoid silently overwriting the evidence behind an interpretation.
Research outputs are not globally ignored by Git; retain relevant reviewed
summaries and plots while keeping temporary artifacts local.

## Machine-readable record

Experiment 01's JSON record contains:

- Experiment ID, run ID/time, command, source revision and dirty-state indicator,
  source hashes, Python version, and relevant dependency versions.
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

## Figures

Label axes, units, state parameters, and comparison curves. Link each figure to
its summary and show error or resolution dependence where relevant. Visualization
is evidence only when the underlying measured quantities and method are recorded.
Experiment 01 saves mass and momentum versus anisotropy, error versus sample
count, and opposing-beam mass as PNG and SVG, plus a 3D directional-density PNG.
See its [method and output description](../experiments/01_null_sphere_mass/README.md)
for the plotted comparisons and display subsampling.
