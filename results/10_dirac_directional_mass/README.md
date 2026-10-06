# Experiment 10 — recorded evidence

The [reviewed run](runs/20260913T220926_559034Z/report.md) records **PASS: 31/31
acceptance checks**. See the [strict summary and source provenance](runs/20260913T220926_559034Z/summary.json)
and [method](../../experiments/10_dirac_directional_mass/README.md).

Dirac basis, metric (+---), c=hbar=1, target m=1. The isotropic, dipole, qz,
qxy, mixed and deterministic random states reuse Experiment 09 construction.
Their A, B and integrated masses appear in the report and
[state table](runs/20260913T220926_559034Z/states.csv). Gamma/alpha/beta calibration
has zero maximum entry residual. Every nonzero-energy branch has degeneracy two.

| Measurement | Recorded maximum |
|---|---:|
| Matched invariant mass error | 6.66134e-16 |
| Positive/negative energy spectrum difference | 1.77636e-15 |
| Positive projector difference, Frobenius | 1.12732e-15 |
| Negative projector difference, Frobenius | 1.28273e-15 |
| H squared / KG mass-shell residual, Frobenius | 5.02434e-15 |
| Full spinor L2 difference | 1.04431e-14 |
| Full spinor Linf difference | 2.96088e-15 |
| Exact-invariant spinor difference | 0 |
| Density Linf difference | 3.05311e-16 |
| Current Linf difference, all axes | 2.77122e-16 |
| Spin expectation difference, all axes | 2.69229e-15 |
| Energy expectation difference | 2.44249e-15 |
| Rest positive/negative phase error | 1.417e-14 |
| Norm drift, all runs | 1.55431e-15 |
| Absolute energy drift, all runs | 1.9984e-15 |
| Aligned massless spectrum residual | 4.44089e-16 |
| Aligned massless spinor difference | 0 |
| Massless zero-mode error | 2.22045e-16 |
| qz/qxy relative full-state L2 distance | 0.388973 |
| qz/qxy higher-angular-power distance | 0.00679061 |
| qz/qxy spinor evolution difference | 0 |
| +1% mass, generic spinor L2 difference | 0.132463 |
| +2% mass, generic spinor L2 difference | 0.265013 |
| +5% mass, generic spinor L2 difference | 0.656718 |

All five packet types pass: positive, negative, mixed, generic four-component,
and initially spin-polarized. Changed directional mass reproduces ordinary
changed-mass spectra, projectors and observables. Negative energy is not negative
mass. Spin and antiparticle structure are supplied by standard Dirac theory.

| Sphere samples | Unrescaled mass error | Unrescaled spinor L2 | Matched spinor L2 |
|---|---:|---:|---:|
| 500 | 1.22789e-5 | 1.62339e-4 | 1.04431e-14 |
| 2000 | 1.21344e-6 | 1.60429e-5 | 5.65774e-15 |
| 10000 | 2.04045e-7 | 2.69767e-6 | 6.90089e-15 |

Sphere convergence uses fixed-continuum normalization, separately from sampled
mass matching and exact-target controls. The mass-error perturbation bound is
checked. Independent Fourier refinement reaches roundoff at 128 points; the
512-point worst L2 error against 2048 points is 6.85404e-16. Doubling the physical
domain gives Linf error 4.86797e-16. Exact Fourier evolution eliminates timestep
error while retaining the spatial and quadrature convergence controls.

The run contains fourteen CSV tables, compressed arrays, strict JSON, a report
with answers A–J, and nine figures in PNG/SVG. All nine PNG figures were visually
inspected for labeling, overlap, and layout:

1. [Different directional states, same Dirac mass](runs/20260913T220926_559034Z/figures/01_directional_states.png)
2. [Directional invariant reproduces Dirac energy spectrum](runs/20260913T220926_559034Z/figures/02_energy_spectrum.png)
3. [Dirac squared reproduces the KG mass shell](runs/20260913T220926_559034Z/figures/03_kg_bridge.png)
4. [Same mass gives same wave-packet evolution](runs/20260913T220926_559034Z/figures/04_wave_packet.png)
5. [Hidden directional structure is invisible to free Dirac](runs/20260913T220926_559034Z/figures/05_hidden_structure.png)
6. [Dirac observables remain unchanged](runs/20260913T220926_559034Z/figures/06_observables.png)
7. [Dirac responds when invariant mass changes](runs/20260913T220926_559034Z/figures/07_mass_mismatch.png)
8. [Directional massless limit reproduces massless Dirac](runs/20260913T220926_559034Z/figures/08_massless_limit.png)
9. [Field difference converges to zero](runs/20260913T220926_559034Z/figures/09_convergence.png)

This supports a compatible representation of invariant mass in both standard
free Klein-Gordon and standard free Dirac dynamics. It does not derive Dirac,
spin, Pauli matrices, 4pi behavior or antiparticles from rho, and does not
establish literal null constituents or new observable degrees of freedom.
The research map retains the questions about physical literalness and second
moments / stress-energy consistency. Implementation stops after Experiment 10.

Validation: **306 repository tests passed** using
`.venv\Scripts\python.exe -m pytest -q --basetemp .pytest_cache/dirac10-full`.
Independent tests include SciPy expm, signed traveling-wave phases, massless
translation, degenerate basis rotations, composition, and output/no-overwrite
behavior. `git diff --check` passed. All retained source SHA-256 hashes match
the implementation; all 33 checked Experiment 09 source and result files retain
their pre-task hashes. Existing uncommitted Experiment 08/09 work is preserved.
