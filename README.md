# Projection Lab

Projection Lab is a computational notebook for investigating a geometric
intuition about time, directional momentum, and internal structure.

The project begins from deliberately speculative assumptions and turns them into
small experiments that can be compared with known relativistic and quantum
mathematics. Rediscovering an existing result counts as useful. Producing a
falsifying result counts as useful. The goal is to find exactly where the intuition
agrees with, reduces to, or departs from established structures, one claim at a
time. This is an exploratory laboratory, not a claim to a new theory of everything.

## Current scope

**Experiment 01 implements the special-relativity calibration** with isotropic
and smoothly biased spheres, an aligned point beam, and opposing point beams.
It saves measurements, analytic comparisons, convergence checks, and figures.
The [recorded calibration](results/01_null_sphere_mass/runs/20260908T064539_900881Z/summary.json)
passes all declared checks. **Experiment 03 measures angular information lost
by reduction to total four-momentum**, comparing seven nonnegative distributions
with matched rest or moving targets. Its [recorded run](results/03_angular_modes/runs/20260908T160634_655628Z/report.md)
passes the moment, distance, angular-mode, and convergence checks.
Experiments 02 and 04–06 remain stubs;
phase, Clifford algebra, spinors, gravity, and neural networks are outside the
implemented scope.

## Starting object and conventions

The initial object is a nonnegative directional momentum density
`rho(n_hat)` over the unit sphere, with solid-angle measure `dOmega`:

```text
A = integral rho(n_hat) dOmega
B = integral rho(n_hat) n_hat dOmega

Q = (A, B) = (E/c, p)
(mc)^2 = A^2 - |B|^2
       = double_integral rho(n_hat) rho(n_hat_prime)
         [1 - n_hat dot n_hat_prime] dOmega dOmega_prime
```

**ESTABLISHED:** This is the invariant mass of a collection of future-directed
null four-momenta, using metric signature `(+---)`. This known mathematical
equivalence is the calibration target; Experiment 01 tests its numerical
realization.

**INTERPRETATION:** A rest state can be visualized as balanced directional
contributions, retaining their structure even when their vector sum is zero.
Isotropy is one way to achieve balance; a balanced state need not be isotropic.

**SPECULATIVE:** Local temporal progression might motivate such directional
relationships; retained angular, phase, or ordering information might support
further structure. These bridges remain questions to test.

`rho` has momentum units per solid angle. For sampled densities, geometric
quadrature weights `w_i` approximate `dOmega` and sum to `4*pi`; the integrated
directional contribution is `rho_i*w_i`. Discrete point beams instead carry
integrated momentum weights directly. Do not apply solid-angle weights to them
a second time. All four-vector components have momentum units; any later use of
`c = 1` must be recorded. Boosts use an active convention: a rest state boosted
by `+v` has momentum `+gamma*m*v`.

## Experiment roadmap

| Experiment | Bounded question | Comparison / outcome sought |
| --- | --- | --- |
| [01 — Null Sphere Mass](experiments/01_null_sphere_mass/README.md) | Can directional sums reproduce invariant mass? | Implemented calibration: isotropic, aligned, opposing beams, and smooth anisotropy. |
| [02 — Directional Boost](experiments/02_directional_boost/README.md) | How does the complete distribution transform? | Boost the underlying contributions and integrate; compare with the transformed four-vector. |
| [03 — Angular Modes](experiments/03_angular_modes/README.md) | What survives beyond `A` and `B`? | Implemented: distinct positive densities share four-momentum while retaining quadrupole structure. |
| [04 — Phase Winding](experiments/04_phase_winding/README.md) | Can balanced states retain phase or circulation structure? | Specify the phase domain and topology without assuming spin. |
| [05 — Clifford Holonomy](experiments/05_clifford_holonomy/README.md) | What does transformation order retain? | Compare with Lorentz/Clifford algebra and Wigner/Thomas rotation. |
| [06 — Spinor Emergence](experiments/06_spinor_emergence/README.md) | Can justified ingredients yield spinor-like behavior? | Test `2*pi` / `4*pi` returns and audit whether the necessary structure was inserted. |

The sequence is a research map, not a requirement to implement everything at
once. Each experiment must state its own inputs, assumptions, comparison, and
falsification criteria. Gravity-like behavior is a separate future branch in the
[research map](notes/research_map.md).

## Setup and execution

Use Python 3.12 or later. From the repository root:

```sh
python -m venv .venv
```

Activate the environment with `.venv\Scripts\Activate.ps1` in PowerShell or
`source .venv/bin/activate` on macOS/Linux, then install:

```sh
python -m pip install -e ".[dev]"
python experiments/01_null_sphere_mass/experiment.py
```

On Windows, activation is optional: use `.venv\Scripts\python.exe` in place of
`python` for both commands. Experiment 01 uses deterministic Fibonacci sphere
samples at `N = 100, 500, 2000, 10000`, a 41-value anisotropy sweep from `-0.95`
to `+0.95`, and a 51-value opposing-beam sweep. Its default output is a new
timestamped directory under `results/01_null_sphere_mass/runs/`, containing
`summary.json`, `measurements.csv`, and `figures/`. Use `--output-dir PATH` to
choose a destination; existing run artifacts are not overwritten. See the
[experiment method and tolerances](experiments/01_null_sphere_mass/README.md)
before interpreting results.

Run the independent angular-information experiment with:

```sh
python experiments/03_angular_modes/experiment.py
```

It uses the same four resolutions and saves JSON, four CSV tables, a report,
and five figures in a new folder under `results/03_angular_modes/runs/`.
The [experiment documentation](experiments/03_angular_modes/README.md) specifies
the exact densities, analytic references, and predeclared tolerances. SciPy 1.15+
is required for its spherical-harmonic API.

Experiments 02 and 04–06 still print a scaffold notice, perform no calculations, and
write no files. Shared interfaces needed only by those experiments remain
explicit stubs.

NumPy, SciPy, Matplotlib, and SymPy are the research dependencies. Pytest is in
the `dev` extra. No machine-learning or automatic-differentiation frameworks are
included. Run the analytic, numerical, and experiment-output checks with:

```sh
python -m pytest
```

The experiment exits with status `0` when calibration passes, `1` when its
checks leave calibration unresolved, or `2` for invalid command-line input.
Passing tests checks the implementation; retained experiment outputs provide
the measurements and provenance for a particular run.

## Repository organization

- `experiments/`: separate plans and entry points for the six bounded experiments.
- `src/projection_lab/`: small shared sphere, distribution, relativity, and analysis interfaces.
- `symbolic/`: future symbolic derivations and algebra checks.
- `simulations/`: future reusable simulation drivers, when justified.
- `results/`: provenance, machine-readable summaries, and figures from actual runs.
- `notes/`: [assumptions](notes/assumptions.md), [research map](notes/research_map.md),
  [glossary](notes/glossary.md), and [experiment template](notes/experiment_template.md).
- `tests/`: analytic benchmarks, numerical convergence, and output validation.

## Research and coding discipline

Keep **ESTABLISHED**, **INTERPRETATION**, and **SPECULATIVE** claims distinct.
Record whether a tested construction reproduces established physics, is
mathematically equivalent to known physics, fails, requires extra assumptions,
or produces unresolved structure. Experiment 01 reproduces its established
benchmarks within the declared targets. A failure of one version does not automatically decide every later
question.

Prefer explicit equations, small functions, readable numerical experiments, and
comments explaining physical meaning. Record deterministic seeds whenever
randomness is used. Set tolerances before judging agreement and check numerical
convergence before calling a discrepancy a physical failure. Avoid premature
abstractions, optimization, deep class hierarchies, and AI architecture code.

Experiments 01 and 03 save machine-readable summaries and plots under their
results directories. See the [results discipline](results/README.md) for provenance and
interpretation requirements. No placeholder measurements or fabricated plots
belong in those directories.
