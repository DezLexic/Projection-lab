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

This repository contains documentation and Python stubs only. No experiment has
been implemented or run, and no research results have been generated.
**Experiment 01 is the next independent unit of work.** Its implementation should
not require phase, Clifford algebra, spinors, gravity, or a neural network.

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
equivalence is the calibration target; the repository has not yet verified it
numerically.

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
| [01 — Null Sphere Mass](experiments/01_null_sphere_mass/README.md) | Can directional sums reproduce invariant mass? | Special-relativity calibration: isotropic, aligned, opposing beams. |
| [02 — Directional Boost](experiments/02_directional_boost/README.md) | How does the complete distribution transform? | Boost the underlying contributions and integrate; compare with the transformed four-vector. |
| [03 — Angular Modes](experiments/03_angular_modes/README.md) | What survives beyond `A` and `B`? | Distinguish states with equal four-momentum using higher angular modes. |
| [04 — Phase Winding](experiments/04_phase_winding/README.md) | Can balanced states retain phase or circulation structure? | Specify the phase domain and topology without assuming spin. |
| [05 — Clifford Holonomy](experiments/05_clifford_holonomy/README.md) | What does transformation order retain? | Compare with Lorentz/Clifford algebra and Wigner/Thomas rotation. |
| [06 — Spinor Emergence](experiments/06_spinor_emergence/README.md) | Can justified ingredients yield spinor-like behavior? | Test `2*pi` / `4*pi` returns and audit whether the necessary structure was inserted. |

The sequence is a research map, not a requirement to implement everything at
once. Each experiment must state its own inputs, assumptions, comparison, and
falsification criteria. Gravity-like behavior is a separate future branch in the
[research map](notes/research_map.md).

## Setup and stub execution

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
`python` for both commands. Each `experiment.py` currently prints a scaffold
notice, performs no calculations, and writes no files. Shared numerical
interfaces raise `NotImplementedError` until implemented.

NumPy, SciPy, Matplotlib, and SymPy are the research dependencies. Pytest is in
the `dev` extra. No machine-learning or automatic-differentiation frameworks are
included. Once Experiment 01 gains meaningful analytic and numerical checks, run:

```sh
python -m pytest
```

The current `tests/` directory is only a package placeholder; pytest will collect
no tests and return exit code 5. This is not evidence that any physics passed.

## Repository organization

- `experiments/`: separate plans and entry points for the six bounded experiments.
- `src/projection_lab/`: small shared sphere, distribution, relativity, and analysis interfaces.
- `symbolic/`: future symbolic derivations and algebra checks.
- `simulations/`: future reusable simulation drivers, when justified.
- `results/`: provenance, machine-readable summaries, and figures from actual runs.
- `notes/`: [assumptions](notes/assumptions.md), [research map](notes/research_map.md),
  [glossary](notes/glossary.md), and [experiment template](notes/experiment_template.md).
- `tests/`: future checks against analytic benchmarks and numerical convergence.

## Research and coding discipline

Keep **ESTABLISHED**, **INTERPRETATION**, and **SPECULATIVE** claims distinct.
Record whether a tested construction reproduces established physics, is
mathematically equivalent to known physics, fails, requires extra assumptions,
or produces unresolved structure. These are possible outcomes, not current
findings. A failure of one version does not automatically decide every later
question.

Prefer explicit equations, small functions, readable numerical experiments, and
comments explaining physical meaning. Record deterministic seeds whenever
randomness is used. Set tolerances before judging agreement and check numerical
convergence before calling a discrepancy a physical failure. Avoid premature
abstractions, optimization, deep class hierarchies, and AI architecture code.

Every implemented experiment should eventually save a machine-readable summary
and plots under `results/<experiment>/`. See the [results discipline](results/README.md)
for the proposed record. No placeholder measurements or fabricated plots belong
in those directories.
