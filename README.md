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
**Experiment 04 tests whether controlled angular interactions can detect those
differences.** Its low-order kernel is blind within integration error; adding an
`l=2` term yields finite, analytically predicted response contrasts. See the
[method and recorded results](experiments/04_hidden_structure_dynamics/README.md).
**Experiment 05 retains scalar phase at fixed directional density.** Conjugate
states carry opposite phase gradients and defect winding with matched
four-momentum; fixed overlaps distinguish them. Smooth defect-free phase has
zero winding. See the [method and recorded results](experiments/05_phase_winding/README.md).
**Experiment 06 tests ordered Lorentz orientation.** Noncommuting boosts retain
history despite zero signed parameter totals; small loops reproduce the known
cross-product rotation generator. Finite boost terms are measured, and the vector
representation returns at 2pi. See the [method and results](experiments/06_clifford_holonomy/README.md).
**Experiment 07 lifts the same Lorentz transformations into SL(2,C).** Its
standard double cover retains a sign invisible to vectors: 2π reaches −I and
4π returns to +I. Exact Experiment 06 holonomies agree under the covering map.
See the [method and results](experiments/07_spinor_emergence/README.md).
This deliberately introduced representation does not derive physical spin from
delta_tau. Experiment 02 remains a stub; gravity and neural networks are outside
the implemented scope.

**Experiment 08 returns to the effective directional sphere and its original
mass invariant.** It evolves nonnegative directional densities under local
surface diffusion and one cubic reaction rule, then evaluates stable patterns.
Diffusion leaves a continuous isotropic amplitude family; the cubic rule selects
one coefficient-dependent isotropic amplitude. Neither produces multiple stable
angular families or a qualifying mass gap. See the
[method](experiments/08_stable_directional_modes/README.md) and
[recorded evidence](results/08_stable_directional_modes/README.md).
The sphere is an effective directional state space, with no claim about literal
particle interior structure. This branch introduces no spin construction.

**Experiment 09 tests Klein-Gordon directional-mass equivalence.** Six distinct
positive rho families share m=1 and reproduce ordinary free KG dispersion and
wave-packet evolution. Independent sphere/spatial refinement, exact-invariant,
energy, deliberate-mismatch, and massless controls calibrate the identity.
This is a compatible representation of mass, not a derivation of KG or evidence
for additional physical angular degrees of freedom. See the
[method](experiments/09_kg_directional_mass/README.md) and
[recorded evidence](results/09_kg_directional_mass/README.md).

**Experiment 10 tests Dirac directional-mass equivalence.** The six Experiment 09
families supply only their scalar invariant to the existing four-component Dirac
Hamiltonian. Gamma calibration, both energy branches and projectors, exact packet
evolution, density/current/spin observables, rest phases, mass mismatch, massless
and independent convergence controls test compatibility with free Dirac.
See the [method](experiments/10_dirac_directional_mass/README.md) and
[recorded evidence](results/10_dirac_directional_mass/README.md). No spin or
antiparticle structure is derived from rho. Implementation stops after Experiment 10.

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
| [04 — Hidden Structure Dynamics](experiments/04_hidden_structure_dynamics/README.md) | When can an interaction detect angular information absent from four-momentum? | Implemented: low-order negative control, quadrupole probes, orientation signatures, and convergence. No time evolution assumed. |
| [05 — Phase Winding](experiments/05_phase_winding/README.md) | What information does phase add at fixed density? | Implemented: gradients, interference, opposite defect charges, and the limitation of smooth scalar phase on S². |
| [06 — Clifford Holonomy](experiments/06_clifford_holonomy/README.md) | What does transformation order retain? | Implemented: Lorentz holonomy and ordered history, arbitrary-direction cross products, finite boost terms, and 2pi vector return. |
| [07 — Spinor Lift and the Double Cover](experiments/07_spinor_emergence/README.md) | What information does the standard spin lift add to the same Lorentz transformations? | Implemented: sign kernel, 2π/4π return, bilinear blindness, relative interference, and exact Experiment 06 holonomy lift. No physical spin derivation. |
| [08 — Stable Directional Modes](experiments/08_stable_directional_modes/README.md) | Can simple positive local surface dynamics select stable angular families with distinct invariant masses? | Implemented: diffusion and cubic reaction controls, amplitude scaling, vacuum stability, harmonic decay, parameter and resolution convergence; continuous / single isotropic family, no qualifying mass gap. |
| [09 — Klein-Gordon Directional-Mass Equivalence](experiments/09_kg_directional_mass/README.md) | Can the directional invariant replace the existing KG mass parameter? | Implemented: same invariant gives same free KG; hidden angular information is invisible; changed mass and massless controls behave as ordinary KG. |
| [10 — Dirac Directional-Mass Equivalence](experiments/10_dirac_directional_mass/README.md) | Can the same invariant replace the existing Dirac mass parameter? | Implemented: signed spectra, projectors, four-component evolution and observables; ordinary spin structure retained, with mismatch and massless controls. |

The sequence is a research map, not a requirement to implement everything at
once. Each experiment must state its own inputs, assumptions, comparison, and
falsification criteria. Gravity-like behavior is a separate future branch in the
[research map](notes/research_map.md).

## Setup and execution

Run Experiment 10 from the repository root with:

```sh
python experiments/10_dirac_directional_mass/experiment.py
```

It writes a fresh `results/10_dirac_directional_mass/runs/<UTC run ID>/` with
strict JSON, fourteen CSV tables, arrays, a report, and nine PNG/SVG figures.
The 31 acceptance checks include independent sphere and Fourier-grid refinement.
`--output-dir PATH` must name a new directory. No stress-energy experiment is implemented.

Run Experiment 09 from the repository root with:

```sh
python experiments/09_kg_directional_mass/experiment.py
```

On Windows use `.venv\Scripts\python.exe`. Each fresh
`results/09_kg_directional_mass/runs/<UTC run ID>/` records strict JSON, twelve
CSV tables, arrays, a report, and seven PNG/SVG figures. Sphere N=500,2000,10000
and KG spatial/time-observation resolutions are checked independently.
`--output-dir PATH` must name a new directory. Experiment 10 extends this separate
mass-interpretation branch to the standard free Dirac equation.

Run Experiment 08 from the repository root with:

```sh
python experiments/08_stable_directional_modes/experiment.py
```

It uses N=512,2048,9800 equal-area finite-volume cells, eleven initial patterns,
a 27-point reaction parameter grid, and independent scaling, near-vacuum,
angular decay and timestep controls. A fresh
`results/08_stable_directional_modes/runs/<UTC run ID>/` contains a self-contained
report, strict JSON, eleven CSV tables, state arrays, and eight PNG/SVG figures.
Use `--output-dir PATH` for a new destination. Existing artifacts are not
overwritten.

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

Run the controlled-interaction experiment with:

```sh
python experiments/04_hidden_structure_dynamics/experiment.py
```

It reuses the exact Experiment 03 constructors from `projection_lab.angular_states`
and audits the matched-state precondition before interaction measurements. Default
resolutions are `500, 2000, 10000`, with 73 probe angles on each of two meridians
at the finest grid. Each new `results/04_hidden_structure_dynamics/runs/<UTC run ID>/`
contains strict JSON, ten CSV tables, a report, and four figures in PNG and SVG.
Use `--samples`, `--angle-count`, or `--output-dir` to configure a run. Existing
artifacts are never overwritten. This experiment stops at controlled responses;
it introduces no phase, spin, or time-evolution model.

Run the scalar-phase experiment with:

```sh
python experiments/05_phase_winding/experiment.py
```

It uses `psi=sqrt(rho)*exp(i*chi)` with unchanged density integration conventions,
at N=500,2000,10000. Each new `results/05_phase_winding/runs/<UTC run ID>/` holds
strict JSON, eight CSV tables, a report, and six PNG/SVG figures. It records
branch checks, sphere and loop refinement, core resolution and divergent vortex
phase-gradient norms explicitly. No time-evolution or spin model is introduced.

Run the Lorentz-orientation experiment with:

```sh
python experiments/06_clifford_holonomy/experiment.py
```

It uses explicit real 4x4 generators, 31x31 parameter pairs, five small-loop
refinements, and 67 deterministic direction pairs. Each new
`results/06_clifford_holonomy/runs/<UTC run ID>/` contains strict JSON, 13 CSV
tables, a report, and six PNG/SVG figures. The delta_tau mapping is explicitly
separated as a toy interpretation. No spin representation is introduced.

Run the spin-group lift experiment with:

```sh
python experiments/07_spinor_emergence/experiment.py
```

Each new `results/07_spinor_emergence/runs/<UTC run ID>/` contains strict JSON,
15 CSV tables, a report, and six PNG/SVG figures. It checks 130 transformations,
135 four-vectors, 46 exact boost loops, and incremental paths at three resolutions.
The half-angle generators are declared standard representation inputs. Physical
state selection remains unresolved. Experiment 02 still prints a scaffold notice
and writes no files. Experiments 08 through 10 are the separate directional-mass branch above.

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

The [shadow sandbox](simulations/overlapping_projections/README.md) is a literal
point-light / opaque-sphere geometry experiment in PyVista. It starts with one
source and supports adding, selecting, repositioning, and toggling lights,
sampled shadow intersections, overlap-only viewing, and orbital playback.

- `experiments/`: separate plans and entry points through Experiment 10.
- `src/projection_lab/`: small shared sphere, distribution, relativity, and analysis interfaces.
- `symbolic/`: future symbolic derivations and algebra checks.
- `simulations/`: isolated exploratory visualizations and reusable simulation models.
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

Experiments 01 and 03 through 10 save machine-readable summaries and plots under their
results directories. See the [results discipline](results/README.md) for provenance and
interpretation requirements. No placeholder measurements or fabricated plots
belong in those directories.
