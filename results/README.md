# Results discipline

Experiment 07's [spin-group lift report](07_spinor_emergence/runs/20260909T170659_695247Z/report.md)
records **34 passing checks** of the deliberately introduced SL(2,C) double cover:
sign invariance, boost conventions, metric preservation, 2π/4π returns, bilinear
sign blindness, coherent relative phase, exact Experiment 06 holonomies and
incremental paths. The run contains strict JSON, 15 CSV tables, and six PNG/SVG
figure pairs. The outcome is **standard spin-group double cover reproduced**;
no physical spin or delta_tau-to-spin derivation is claimed. See the
[method](../experiments/07_spinor_emergence/README.md). Optional repeated-loop
accumulation is deferred; finite boost terms are retained in the exact comparison.
The initial passing run is retained; the linked final run corrects Markdown table
headings and makes failure-report wording conditional. Numerical results agree.

Experiment 06's [Lorentz-holonomy report](06_clifford_holonomy/runs/20260908T233130_662828Z/report.md)
records 27 passing checks: scalar U(1) controls, noncommuting boost order,
quadratic loop holonomy, cubic boost corrections, arbitrary-direction cross
products, ordered-history distinctions, and the 2pi vector-return negative
control. The run contains strict JSON, 13 CSV tables, and six PNG/SVG figures.
The outcome is **known Lorentz/Clifford structure reproduced**. Its imposed
delta_tau mapping is explicitly separated from established mathematics; no spin
representation is implemented. See the [method](../experiments/06_clifford_holonomy/README.md).
The initial passing run is retained; the linked run clarifies the linear
projection labels and improves figure annotation placement and contrast.

Experiment 05's [phase-winding report](05_phase_winding/runs/20260908T215531_256900Z/report.md)
records 28 passing checks for matched densities/four-momentum, opposite phase
currents and vortex charges, fixed-probe interference, and zero smooth-phase
winding. It includes three sphere resolutions, independent loop refinement,
eight CSV tables, strict JSON, and six figures in PNG/SVG. The vortex unweighted
phase-gradient norm diverges; the finite current diagnostic is reported
separately. See the [method](../experiments/05_phase_winding/README.md).

Experiment 04's [controlled-interaction report](04_hidden_structure_dynamics/runs/20260908T191742_079597Z/report.md)
records a passing low-order negative control and finite quadrupole sensitivity.
The run contains `summary.json`, `report.md`, ten CSV tables, and four PNG/SVG
figures, with target/probe moments, L2 norms, harmonics, powers, fixed responses,
two orientation sweeps, and convergence at N=500,2000,10000. The initial passing
run remains available; the final run improves figure legend placement and adds
direct evidence links. Both have the same numerical results. See the
[Experiment 04 method](../experiments/04_hidden_structure_dynamics/README.md)
for constants, analytic mode coupling, and acceptance thresholds.

The reserved phase/holonomy/spinor output directories were renamed to
`05_phase_winding`, `06_clifford_holonomy`, and `07_spinor_emergence` with their
empty placeholders preserved. Experiment 05 is now implemented as described
above; Experiments 06 and 07 are now implemented as well. Experiment 07 retains
the historical folder name but is titled Spinor Lift and the Double Cover.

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
