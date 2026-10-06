# Experiment 09 — recorded evidence

The [reviewed run](runs/20260913T210023_019345Z/report.md) records **PASS: 25/25
acceptance checks**. See the [strict summary and source provenance](runs/20260913T210023_019345Z/summary.json)
and [method](../../experiments/09_kg_directional_mass/README.md).

With c=hbar=1, metric (+---), and target m=1, six positive and substantially
different directional states give the same free Klein-Gordon predictions.
This is an algebraically compatible reparameterization of mass, not a derivation
of Klein-Gordon or evidence for literal internal null momenta.

| Measurement | Recorded value |
|---|---:|
| Maximum matched mass error | 6.66134e-16 |
| Maximum dispersion error | 8.88178e-16 |
| Maximum matched field L2 | 1.20531e-14 |
| Maximum matched field Linf | 4.46865e-15 |
| Exact-invariant field difference | 0 |
| Maximum relative energy drift | 2.22045e-16 |
| Maximum matched energy difference | 2.66454e-15 |
| qz/qxy relative full-state L2 distance | 0.388973 |
| qz/qxy higher-angular-power distance | 0.00679061 |
| qz/qxy maximum field L2 distance | 4.934e-15 |
| Fixed-continuum max field error, N=500 | 1.83957e-4 |
| Fixed-continuum max field error, N=10000 | 3.05690e-6 |
| +1% mass: field L2 difference | 0.150118 |
| +5% mass: field L2 difference | 0.744934 |
| Exact aligned-beam massless field/dispersion errors | 0 |

Fixed-continuum normalization measures sphere integration convergence separately
from sampled mass matching. The latter is already at roundoff. Independent KG
spatial refinement reaches roundoff at 256 points; exact time evolution removes
timestep error. The report contains every A/B/mass, spectrum, plane-wave residual,
resolution table, energy diagnostic, and explicit answers A–G.

The run contains twelve CSV tables, compressed sampled arrays, strict JSON, a
report, and seven figures in PNG/SVG. All figures were visually inspected:

1. [Different directional states, same invariant mass](runs/20260913T210023_019345Z/figures/01_directional_states.png)
2. [Directional invariant reproduces KG dispersion](runs/20260913T210023_019345Z/figures/02_dispersion.png)
3. [Same mass gives same wave-packet evolution](runs/20260913T210023_019345Z/figures/03_wave_packet.png)
4. [Field difference converges to zero](runs/20260913T210023_019345Z/figures/04_convergence.png)
5. [Hidden angular structure is invisible to KG](runs/20260913T210023_019345Z/figures/05_hidden_structure.png)
6. [KG responds to changed invariant mass](runs/20260913T210023_019345Z/figures/06_mass_mismatch.png)
7. [Directional massless limit](runs/20260913T210023_019345Z/figures/07_massless_limit.png)

Validation: the full repository suite passed **281 tests** with
`.venv\Scripts\python.exe -m pytest -q --basetemp .pytest_cache/kg09-full-1`.
The writable workspace base avoids the machine's inaccessible default pytest
temporary directory. Tests include independent product-quadrature normalization,
analytic traveling waves with nonzero initial velocity, composition of evolution,
massless zero modes, residual refinement, deliberately wrong masses, and output
integrity/no-overwrite behavior. `git diff --check` also passed.

Earlier experiment results remain unchanged. No Dirac experiment is implemented.
