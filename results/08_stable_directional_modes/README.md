# Experiment 08 results

The sphere is an effective directional state space; these results make no claim
about literal particle interior structure.

The reviewed full-resolution run is
[20260909T215425_859267Z](runs/20260909T215425_859267Z/report.md).
Its [strict summary and provenance](runs/20260909T215425_859267Z/summary.json)
records all 15 numerical acceptance checks as passing, with scientific outcome
**PASS-B / PASS-C**. The earlier run is retained; the reviewed run includes the
final figure-axis and report-formatting corrections.

Both `rho_t=D Delta_S2 rho` and
`rho_t=D Delta_S2 rho+a rho−b rho³` relax to isotropy. Diffusion permits every
nonnegative constant amplitude. Cubic reaction selects `sqrt(a/b)` at fixed
coefficients; its vacuum is unstable. No multiple stable angular pattern families
or qualifying mass gap are claimed.

N=512,2048,9800; eleven initial patterns under each rule at every N. All 297
parameter-grid trajectories converge. Main final A=M≈12.5663706144 and B≈0;
maximum main mass error is 1.3e-10. Maximum diffusion A drift is below 5.2e-12.
Worst l=1..4 zonal/sectoral decay-rate error falls from 5.01% to 2.43% to 1.12%.
The full report includes exact equations, positivity and convergence definitions,
all family moments, harmonic spectra, scaling/parameter controls, limitations,
and direct answers A–I from the brief.

## Figures

All figures are available as PNG and SVG in the reviewed run.

1. [Directional mass alone is continuous](runs/20260909T215425_859267Z/figures/01_continuous_mass.png)
2. [Surface dynamics from several initial patterns](runs/20260909T215425_859267Z/figures/02_surface_diffusion.png)
3. [Stable directional surface patterns](runs/20260909T215425_859267Z/figures/03_stable_patterns.png)
4. [Initial conditions → final state families](runs/20260909T215425_859267Z/figures/04_initial_to_final.png)
5. [Stable-state mass values](runs/20260909T215425_859267Z/figures/05_stable_mass_values.png)
6. [Scaling test](runs/20260909T215425_859267Z/figures/06_scaling_test.png)
7. [Resolution convergence](runs/20260909T215425_859267Z/figures/07_resolution_convergence.png)
8. [Decay and timestep calibration](runs/20260909T215425_859267Z/figures/08_decay_and_time_calibration.png)

## Reproduce

```sh
python experiments/08_stable_directional_modes/experiment.py
python -m pytest -q --basetemp .pytest_cache/experiment08-reproduction
```

On Windows, `.venv\Scripts\python.exe` can replace `python`. Each experiment run
creates a new timestamped directory. Existing output directories are rejected.
Tests use a repository-local temporary directory to avoid permissions on a
shared Windows pytest temp folder. Experiments 01–07 are unchanged.
